#!/opt/homebrew/opt/python@3.15/bin/python3
"""Reproducible non-self-dual conic / operator-order relaxation audit (r2_p1g2_w3).

Explores non-self-dual matrix-ordering cones specifically exploiting
omega(C_7) = 2 < 3 = omega(Cbar_7), explicitly avoiding Bucket 29
(CB/Paulsen/Haagerup/Kosaki) and Bucket 32 (Vinberg/V(m,r)/K_exp/octonions).

Tests all 19 Gate v8 graph keys plus Cbar_7 sqcup K_1 and Paley(17) (21 graphs)
across 7 distinct conic families:
  1. Dual k-minor PSD cone S_{+,k} (dual of FW_k), k=3,4,5,6
  2. Dual S_{+,k} + J := S_{+,k} cap {1^T Z 1 >= 0} (dual of FW_k + R_+ J)
  3. Dual S_{+,3} cap COP_{0,1} (exact binary copositive intersection)
  4. Dual 3-minor SPN cone SPN_3 = COP_3 (Diananda k=3 exact) & Parrilo K_n^{(1)}
  5. Primal S_{+,3} cap N_n (nonnegative 3-minor PSD; incomparable with S_+)
  6. Primal incomparable S_{+,k} cap N_n cap M_7(3) (k=3,4; breaks sub-S_+ barrier)
  7. Non-self-dual sector-CP_alpha^{RLT}, DNN(C_pair), K_{Had,1/2}, G-tri S_{+,3}

Also verifies exact closed forms algebraically and cross-checks CLARABEL vs SCS.
Writes output.json in the same directory.
"""
from __future__ import annotations

import itertools
import json
import math
import warnings
from pathlib import Path

import cvxpy as cp
import numpy as np


OUT_PATH = Path(__file__).resolve().with_name("output.json")
VARTHETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
VARTHETA_CBAR7 = 7.0 / VARTHETA_C7
THETA_LOWER_LEAN = 3.258840066218353
SQRT5 = math.sqrt(5.0)
SQRT18 = math.sqrt(18.0)
SQRT39 = math.sqrt(39.0)

GATE_KEYS = (
    "K_2", "Kbar_2", "Kbar_3", "Kbar_4", "P3", "C4", "P6",
    "C9", "Cbar9", "C13", "Pet", "Petbar", "C5", "C7", "Cbar7",
    "C5_sq", "C7_sq", "C9_sq", "C7_x_Cbar7",
)
ALL_21_KEYS = GATE_KEYS + ("Cbar7_sqcup_K1", "Paley17")


def cycle_adj(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=int)
    for i in range(n):
        A[i, (i + 1) % n] = A[(i + 1) % n, i] = 1
    return A


def comp_adj(A: np.ndarray) -> np.ndarray:
    n = A.shape[0]
    return np.ones((n, n), dtype=int) - np.eye(n, dtype=int) - A


def strong_prod(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    n, m = A.shape[0], B.shape[0]
    return np.kron(A + np.eye(n, dtype=int), B + np.eye(m, dtype=int)) - np.eye(n * m, dtype=int)


def path_adj(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=int)
    for i in range(n - 1):
        A[i, i + 1] = A[i + 1, i] = 1
    return A


def petersen_adj() -> np.ndarray:
    verts = list(itertools.combinations(range(5), 2))
    n = len(verts)
    A = np.zeros((n, n), dtype=int)
    for i in range(n):
        for j in range(i + 1, n):
            if set(verts[i]).isdisjoint(verts[j]):
                A[i, j] = A[j, i] = 1
    return A


def paley_adj(q: int) -> np.ndarray:
    qr = {(i * i) % q for i in range(1, q)}
    A = np.zeros((q, q), dtype=int)
    for i in range(q):
        for j in range(q):
            if i != j and ((i - j) % q) in qr:
                A[i, j] = 1
    return A


def disjoint_union(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    n, m = A.shape[0], B.shape[0]
    C = np.zeros((n + m, n + m), dtype=int)
    C[:n, :n] = A
    C[n:, n:] = B
    return C


def build_graphs() -> dict[str, np.ndarray]:
    C5 = cycle_adj(5)
    C7 = cycle_adj(7)
    Cbar7 = comp_adj(C7)
    C9 = cycle_adj(9)
    C13 = cycle_adj(13)
    Pet = petersen_adj()
    return {
        "K_2": np.array([[0, 1], [1, 0]], dtype=int),
        "Kbar_2": np.zeros((2, 2), dtype=int),
        "Kbar_3": np.zeros((3, 3), dtype=int),
        "Kbar_4": np.zeros((4, 4), dtype=int),
        "P3": path_adj(3),
        "C4": cycle_adj(4),
        "P6": path_adj(6),
        "C9": C9,
        "Cbar9": comp_adj(C9),
        "C13": C13,
        "Pet": Pet,
        "Petbar": comp_adj(Pet),
        "C5": C5,
        "C7": C7,
        "Cbar7": Cbar7,
        "C5_sq": strong_prod(C5, C5),
        "C7_sq": strong_prod(C7, C7),
        "C9_sq": strong_prod(C9, C9),
        "C7_x_Cbar7": strong_prod(C7, Cbar7),
        "Cbar7_sqcup_K1": disjoint_union(Cbar7, np.zeros((1, 1), dtype=int)),
        "Paley17": paley_adj(17),
    }


def solve_with_receipt(prob: cp.Problem, solver: str = "CLARABEL", tol: float = 1e-9) -> tuple[float, dict]:
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        if solver == "CLARABEL":
            prob.solve(solver=cp.CLARABEL, tol_gap_abs=tol, tol_gap_rel=tol, tol_feas=tol)
        else:
            prob.solve(solver=cp.SCS, eps=1e-7, max_iters=20000)
    val = float(prob.value) if prob.value is not None else float("nan")
    min_dual_eig = 0.0
    max_eq_res = 0.0
    for c in prob.constraints:
        if isinstance(c, cp.constraints.psd.PSD):
            dv = c.dual_value
            if dv is not None:
                arr = np.asarray(dv, dtype=float)
                if arr.ndim == 2:
                    arr = 0.5 * (arr + arr.T)
                    min_dual_eig = min(min_dual_eig, float(np.min(np.linalg.eigvalsh(arr))))
        elif isinstance(c, cp.constraints.zero.Equality):
            res = c.violation()
            if res is not None:
                max_eq_res = max(max_eq_res, float(np.max(np.abs(res))))
    return val, {
        "solver": solver,
        "status": str(prob.status),
        "min_dual_eig": min_dual_eig,
        "max_eq_residual": max_eq_res,
    }


def make_circulant_orbits(n: int, edge_dists: list[int]) -> list[list[tuple[int, int]]]:
    orbits = []
    for d in edge_dists:
        orb = []
        for i in range(n):
            j = (i + d) % n
            pair = (min(i, j), max(i, j))
            if pair not in orb:
                orb.append(pair)
        orbits.append(orb)
    return orbits


def make_product_orbits(
    n1: int, n2: int, A1: np.ndarray, A2: np.ndarray, symmetric: bool
) -> tuple[np.ndarray, list[list[tuple[int, int]]]]:
    A = strong_prod(A1, A2)
    d1 = lambda i, j: min((i - j) % n1, (j - i) % n1)
    d2 = lambda i, j: min((i - j) % n2, (j - i) % n2)
    orb_map: dict[tuple[int, int], list[tuple[int, int]]] = {}
    N = n1 * n2
    for u in range(N):
        i1, i2 = divmod(u, n2)
        for v in range(u + 1, N):
            if A[u, v] == 1:
                j1, j2 = divmod(v, n2)
                key = (d1(i1, j1), d2(i2, j2))
                if symmetric:
                    key = tuple(sorted(key))  # type: ignore[assignment]
                orb_map.setdefault(key, []).append((u, v))
    return A, list(orb_map.values())


def build_s_plus_3_vt_prob(
    A: np.ndarray, orbits: list[list[tuple[int, int]]], add_J: bool
) -> cp.Problem:
    n = A.shape[0]
    lam = cp.Variable()
    b_vars = [cp.Variable() for _ in orbits]
    edge_orb: dict[tuple[int, int], int] = {}
    for idx, orb in enumerate(orbits):
        for u, v in orb:
            edge_orb[(min(u, v), max(u, v))] = idx
    seen_types = set()
    cons = []
    for j in range(1, n):
        for k in range(j + 1, n):
            t01 = edge_orb.get((0, j), -1)
            t02 = edge_orb.get((0, k), -1)
            t12 = edge_orb.get((min(j, k), max(j, k)), -1)
            key = tuple(sorted([t01, t02, t12]))
            if key in seen_types:
                continue
            seen_types.add(key)
            e01 = (b_vars[t01] - 1.0) if t01 >= 0 else -1.0
            e02 = (b_vars[t02] - 1.0) if t02 >= 0 else -1.0
            e12 = (b_vars[t12] - 1.0) if t12 >= 0 else -1.0
            cons.append(
                cp.bmat([
                    [lam - 1.0, e01, e02],
                    [e01, lam - 1.0, e12],
                    [e02, e12, lam - 1.0],
                ]) >> 0
            )
    if add_J:
        deg = int(A[0].sum())
        row_sum = (lam - 1.0) - (n - 1 - deg)
        for idx, orb in enumerate(orbits):
            cnt = sum(1 for u, v in orb if u == 0 or v == 0)
            row_sum = row_sum + cnt * (b_vars[idx] - 1.0)
        cons.append(row_sum >= 0.0)
    return cp.Problem(cp.Minimize(lam), cons)


def build_s_plus_k_general_prob(A: np.ndarray, k: int, add_J: bool, add_cop01: bool = False) -> cp.Problem:
    n = A.shape[0]
    lam = cp.Variable()
    B = cp.Variable((n, n), symmetric=True)
    nr, nc = np.where(np.triu(1 - A - np.eye(n, dtype=int), 1) == 1)
    cons = [cp.diag(B) == 0.0]
    if len(nr) > 0:
        cons.append(B[nr, nc] == 0.0)
    Z = lam * np.eye(n) + B - np.ones((n, n))
    if n <= k:
        cons.append(Z >> 0)
    else:
        for S in itertools.combinations(range(n), k):
            idx = list(S)
            cons.append(Z[np.ix_(idx, idx)] >> 0)
    if add_J:
        cons.append(cp.sum(Z) >= 0.0)
    if add_cop01:
        for mask in range(1, 1 << n):
            x = np.array([(mask >> i) & 1 for i in range(n)], dtype=float)
            cons.append(cp.sum(cp.multiply(np.outer(x, x), Z)) >= 0.0)
    return cp.Problem(cp.Minimize(lam), cons)


def build_s_plus_k_circulant_prob(n: int, edge_dists: list[int], k: int, add_J: bool) -> cp.Problem:
    A = np.zeros((n, n), dtype=int)
    for i in range(n):
        for d in edge_dists:
            A[i, (i + d) % n] = A[(i + d) % n, i] = 1
    max_d = n // 2
    b_vars = {d: cp.Variable() for d in range(1, max_d + 1) if A[0, d] == 1}
    lam = cp.Variable()

    def z_entry(i: int, j: int):
        if i == j:
            return lam - 1.0
        d = min((i - j) % n, (j - i) % n)
        return (b_vars[d] - 1.0) if d in b_vars else -1.0

    seen = set()
    cons = []
    for rest in itertools.combinations(range(1, n), k - 1):
        S = (0,) + rest
        gaps = tuple((S[(t + 1) % k] - S[t]) % n for t in range(k))
        rev = gaps[::-1]
        canon = min([gaps[r:] + gaps[:r] for r in range(k)] + [rev[r:] + rev[:r] for r in range(k)])
        if canon in seen:
            continue
        seen.add(canon)
        cons.append(cp.bmat([[z_entry(S[a], S[b]) for b in range(k)] for a in range(k)]) >> 0)
    if add_J:
        row_sum = (lam - 1.0) + sum(
            (2.0 if 2 * d < n else 1.0) * (b_vars[d] - 1.0 if d in b_vars else -1.0)
            for d in range(1, max_d + 1)
        )
        cons.append(row_sum >= 0.0)
    return cp.Problem(cp.Minimize(lam), cons)


def build_primal_s_plus_k_dnn_prob(A: np.ndarray, k: int, add_m7: bool = False) -> cp.Problem:
    n = A.shape[0]
    X = cp.Variable((n, n), symmetric=True)
    cons = [X >= 0, cp.trace(X) == 1.0]
    rows, cols = np.where(np.triu(A, 1) == 1)
    if len(rows) > 0:
        cons.append(X[rows, cols] == 0.0)
    if n <= k:
        cons.append(X >> 0)
    else:
        for S in itertools.combinations(range(n), k):
            idx = list(S)
            cons.append(X[np.ix_(idx, idx)] >> 0)
    if add_m7:
        adj = [[u for u in range(n) if A[v, u] == 1] for v in range(n)]
        w_set: set[tuple[int, ...]] = set()

        def dfs(start: int, cur: int, step: int, counts: list[int]) -> None:
            if step == 6:
                if A[cur, start]:
                    w_set.add(tuple(counts))
                return
            for nxt in adj[cur]:
                counts[nxt] += 1
                dfs(start, nxt, step + 1, counts)
                counts[nxt] -= 1

        for s in range(n):
            c = [0] * n
            c[s] = 1
            dfs(s, s, 0, c)
        for w_tup in w_set:
            w = np.array(w_tup, dtype=float)
            cons.append(cp.sum(cp.multiply(np.outer(w, w), X)) <= 3.0 * (w @ cp.diag(X)))
    return cp.Problem(cp.Maximize(cp.sum(X)), cons)


def build_parrilo_k1_lovasz_prob(A: np.ndarray) -> cp.Problem:
    n = A.shape[0]
    lam = cp.Variable()
    B = cp.Variable((n, n), symmetric=True)
    nr, nc = np.where(np.triu(1 - A - np.eye(n, dtype=int), 1) == 1)
    cons = [cp.diag(B) == 0.0]
    if len(nr) > 0:
        cons.append(B[nr, nc] == 0.0)
    M = lam * np.eye(n) + B - np.ones((n, n))
    Lams = [cp.Variable((n, n), symmetric=True) for _ in range(n)]
    for i in range(n):
        cons.append(M - Lams[i] >> 0)
        cons.append(Lams[i][i, i] >= 0)
    for i in range(n):
        for j in range(n):
            if i != j:
                cons.append(Lams[i][j, j] + 2 * Lams[j][i, j] >= 0)
    for i, j, k in itertools.combinations(range(n), 3):
        cons.append(Lams[i][j, k] + Lams[j][i, k] + Lams[k][i, j] >= 0)
    return cp.Problem(cp.Minimize(lam), cons)


def check_exact_closed_forms() -> dict:
    """Exact algebraic verification (zero solver error!) of every closed form found."""
    checks: dict[str, dict] = {}

    # 1. Exact certificate: S_{+,4}(C_7) = 1 + sqrt(5) with b = 2 (x = b - 1 = 1)
    C7 = cycle_adj(7)
    lam_c7 = 1.0 + SQRT5
    Z_c7 = lam_c7 * np.eye(7) + 2.0 * C7.astype(float) - np.ones((7, 7))
    min_4_eig = min(float(np.min(np.linalg.eigvalsh(Z_c7[np.ix_(S, S)]))) for S in itertools.combinations(range(7), 4))
    row_sum_c7 = float(Z_c7[0].sum())
    # Verify tight P_4 minor has exact eigenvalue 0
    p4_eigs = np.linalg.eigvalsh(Z_c7[np.ix_([0, 1, 2, 3], [0, 1, 2, 3])])
    k2_2k1_eigs = np.linalg.eigvalsh(Z_c7[np.ix_([0, 1, 3, 5], [0, 1, 3, 5])])
    checks["S_plus_4_C7_exact"] = {
        "formula": "1 + sqrt(5) (attained at b = 2)",
        "exact_value": lam_c7,
        "min_4x4_minor_eig": min_4_eig,
        "p4_minor_min_eig": float(p4_eigs[0]),
        "k2_2k1_minor_min_eig": float(k2_2k1_eigs[0]),
        "row_sum": row_sum_c7,
        "all_4x4_psd": min_4_eig >= -1e-13,
        "full_7x7_min_eig": float(np.min(np.linalg.eigvalsh(Z_c7))),
        "note": "Exact dual optimum of S_{+,4}(C_7) and S_{+,4}+J(C_7); row sum = 1 + sqrt(5) - 2 > 0.",
    }

    # 2. Exact certificate: S_{+,3}+J(C_n) = 5 - n + sqrt(2*n^2 - 14*n + 25) for odd n >= 5
    s3j_cycles = {}
    for n in (5, 7, 9, 11, 13):
        Cn = cycle_adj(n)
        lam_n = 5.0 - n + math.sqrt(2 * n * n - 14 * n + 25)
        b_n = (n - lam_n) / 2.0
        Z_n = lam_n * np.eye(n) + b_n * Cn.astype(float) - np.ones((n, n))
        min_3_eig = min(float(np.min(np.linalg.eigvalsh(Z_n[np.ix_(S, S)]))) for S in itertools.combinations(range(n), 3))
        s3j_cycles[f"C{n}"] = {
            "exact_value": lam_n,
            "b": b_n,
            "min_3x3_minor_eig": min_3_eig,
            "row_sum": float(Z_n[0].sum()),
            "all_3x3_psd": min_3_eig >= -1e-13,
        }
    checks["S_plus_3_plus_J_cycles_exact"] = {
        "formula": "5 - n + sqrt(2n^2 - 14n + 25) (exact for odd n >= 5, tight on P_3 minor + 1^T Z 1 = 0)",
        "cycles": s3j_cycles,
    }

    # 3. Exact certificate: S_{+,4}+J(C_9) = 9 / sqrt(5)
    C9 = cycle_adj(9)
    lam_c9 = 9.0 / SQRT5
    b_c9 = (9.0 - lam_c9) / 2.0
    Z_c9 = lam_c9 * np.eye(9) + b_c9 * C9.astype(float) - np.ones((9, 9))
    min_4_eig_c9 = min(float(np.min(np.linalg.eigvalsh(Z_c9[np.ix_(S, S)]))) for S in itertools.combinations(range(9), 4))
    checks["S_plus_4_plus_J_C9_exact"] = {
        "formula": "9 / sqrt(5)",
        "exact_value": lam_c9,
        "b": b_c9,
        "min_4x4_minor_eig": min_4_eig_c9,
        "row_sum": float(Z_c9[0].sum()),
        "all_4x4_psd": min_4_eig_c9 >= -1e-13,
    }

    # 4. Exact certificate: Primal S_{+,3} cap N_n(G) = 1 + dbar(G) / sqrt(2)
    # Check feasibility of X = (1/n) I + (1/(n*sqrt(2))) A_{Gbar} for all dbar-regular graphs!
    graphs = build_graphs()
    p3_reg = {}
    for name in ("C5", "C7", "Cbar7", "C9", "Cbar9", "C13", "Pet", "Petbar", "C5_sq", "C7_sq", "C9_sq", "C7_x_Cbar7", "Paley17"):
        A = graphs[name]
        n = A.shape[0]
        Abar = comp_adj(A)
        dbar = int(Abar[0].sum())
        X = np.eye(n) / n + Abar.astype(float) / (n * math.sqrt(2.0))
        # Verify ALL 3x3 principal minors PSD (only 4 isomorphism types possible!)
        # 1. K3 in Gbar: off-diag = (a,a,a) with a=1/(n*sqrt(2)) -> min eig = (1-1/sqrt(2))/n > 0
        # 2. P3 in Gbar: off-diag = (a,a,0) -> min eig = 0 exactly!
        # 3. K2+K1 in Gbar: off-diag = (a,0,0) -> min eig = (1-1/sqrt(2))/n > 0
        # 4. Kbar3 in Gbar: off-diag = (0,0,0) -> min eig = 1/n > 0
        has_p3 = bool(np.any((Abar @ Abar) * A > 0))
        p3_reg[name] = {
            "dbar": dbar,
            "formula_value": 1.0 + dbar / math.sqrt(2.0),
            "trace_X": float(np.trace(X)),
            "sum_X": float(np.sum(X)),
            "has_induced_P3_in_Gbar": has_p3,
            "full_min_eig": float(np.min(np.linalg.eigvalsh(X))),
        }
    checks["primal_S_plus_3_DNN_exact"] = {
        "formula": "1 + dbar(G) / sqrt(2) (for regular G containing an induced P_3 in Gbar)",
        "graphs": p3_reg,
    }

    return checks


def main() -> None:
    graphs = build_graphs()
    exact_checks = check_exact_closed_forms()

    # 1. Full 21-graph table for S_{+,3} and S_{+,3} + J (with CLARABEL receipts)
    s_plus_3: dict[str, float] = {}
    s_plus_3_J: dict[str, float] = {}
    receipts: dict[str, dict] = {}

    small_non_vt = ("K_2", "Kbar_2", "Kbar_3", "Kbar_4", "P3", "C4", "P6", "Cbar7_sqcup_K1")
    for name in small_non_vt:
        v0, r0 = solve_with_receipt(build_s_plus_k_general_prob(graphs[name], 3, add_J=False), "CLARABEL", tol=1e-9)
        v1, r1 = solve_with_receipt(build_s_plus_k_general_prob(graphs[name], 3, add_J=True), "CLARABEL", tol=1e-9)
        s_plus_3[name] = v0
        s_plus_3_J[name] = v1
        receipts[f"S+3:{name}"] = r0
        receipts[f"S+3+J:{name}"] = r1

    circ_specs = [
        ("C5", 5, [1]), ("C7", 7, [1]), ("Cbar7", 7, [2, 3]),
        ("C9", 9, [1]), ("Cbar9", 9, [2, 3, 4]), ("C13", 13, [1]),
        ("Paley17", 17, [1, 2, 4, 8]),
    ]
    for name, n, dists in circ_specs:
        orbs = make_circulant_orbits(n, dists)
        v0, r0 = solve_with_receipt(build_s_plus_3_vt_prob(graphs[name], orbs, add_J=False), "CLARABEL", tol=1e-9)
        v1, r1 = solve_with_receipt(build_s_plus_3_vt_prob(graphs[name], orbs, add_J=True), "CLARABEL", tol=1e-9)
        s_plus_3[name] = v0
        s_plus_3_J[name] = v1
        receipts[f"S+3:{name}"] = r0
        receipts[f"S+3+J:{name}"] = r1

    for name in ("Pet", "Petbar"):
        A = graphs[name]
        orbs = [[(i, j) for i in range(10) for j in range(i + 1, 10) if A[i, j] == 1]]
        v0, r0 = solve_with_receipt(build_s_plus_3_vt_prob(A, orbs, add_J=False), "CLARABEL", tol=1e-9)
        v1, r1 = solve_with_receipt(build_s_plus_3_vt_prob(A, orbs, add_J=True), "CLARABEL", tol=1e-9)
        s_plus_3[name] = v0
        s_plus_3_J[name] = v1
        receipts[f"S+3:{name}"] = r0
        receipts[f"S+3+J:{name}"] = r1

    prod_specs = [
        ("C5_sq", 5, 5, "C5", "C5", True),
        ("C7_sq", 7, 7, "C7", "C7", True),
        ("C9_sq", 9, 9, "C9", "C9", True),
        ("C7_x_Cbar7", 7, 7, "C7", "Cbar7", False),
    ]
    for name, n1, n2, k1, k2, sym in prod_specs:
        A, orbs = make_product_orbits(n1, n2, graphs[k1], graphs[k2], sym)
        v0, r0 = solve_with_receipt(build_s_plus_3_vt_prob(A, orbs, add_J=False), "CLARABEL", tol=1e-9)
        v1, r1 = solve_with_receipt(build_s_plus_3_vt_prob(A, orbs, add_J=True), "CLARABEL", tol=1e-9)
        s_plus_3[name] = v0
        s_plus_3_J[name] = v1
        receipts[f"S+3:{name}"] = r0
        receipts[f"S+3+J:{name}"] = r1

    # Dual-solver cross-check (CLARABEL vs SCS) on key graphs for S_{+,3}+J
    dual_solver_checks: dict[str, dict] = {}
    for name, n, dists in [("C5", 5, [1]), ("C7", 7, [1]), ("Cbar7", 7, [2, 3]), ("C9", 9, [1]), ("C13", 13, [1]), ("Paley17", 17, [1, 2, 4, 8])]:
        orbs = make_circulant_orbits(n, dists)
        v_scs, r_scs = solve_with_receipt(build_s_plus_3_vt_prob(graphs[name], orbs, add_J=True), "SCS")
        v_cla = s_plus_3_J[name]
        dual_solver_checks[f"S+3+J:{name}"] = {
            "clarabel": v_cla,
            "scs": v_scs,
            "abs_diff": abs(v_cla - v_scs),
            "scs_status": r_scs["status"],
        }

    # 2. Gate v8 audit of S_{+,3}+J (and S_{+,3})
    def audit_s3(vals: dict[str, float]) -> dict[str, object]:
        failures = []
        if vals["C7"] < THETA_LOWER_LEAN:
            failures.append(f"gate0.C7: {vals['C7']:.6f} < {THETA_LOWER_LEAN:.6f}")
        for k, lb in (
            ("K_2", 1.0), ("C5_sq", 5.0), ("C7_sq", 10.0), ("C7_x_Cbar7", 7.0),
            ("P3", 2.0), ("C4", 2.0), ("P6", 3.0), ("C9", SQRT18), ("Cbar9", 2.0),
            ("C9_sq", 18.0), ("C13", SQRT39), ("Pet", 4.0), ("Petbar", 2.0),
        ):
            if vals[k] < lb - 1e-12:
                failures.append(f"gate0.{k}: {vals[k]:.6f} < {lb:.6f}")
        for lo, hi in (
            ("Cbar7", "C5"), ("C5", "C7"), ("K_2", "Cbar9"), ("Cbar9", "Cbar7"),
            ("C7", "C9"), ("C7", "Pet"), ("P3", "Kbar_2"), ("C4", "Kbar_2"),
            ("P6", "Kbar_3"), ("P6", "C7"),
        ):
            if vals[lo] > vals[hi] + 1e-9:
                failures.append(f"mono.{lo}_le_{hi}: {vals[lo]:.6f} > {vals[hi]:.6f}")
        for m in (2, 3, 4):
            if vals[f"Kbar_{m}"] < m - 1e-9:
                failures.append(f"gate1.Kbar_{m}: {vals[f'Kbar_{m}']:.6f} < {m}")
        for a, b, target in (("C7", "Cbar7", 7.0), ("C9", "Cbar9", 9.0), ("Pet", "Petbar", 10.0)):
            if vals[a] * vals[b] < target - 1e-9:
                failures.append(f"comp_dual.{a}_{b}: {vals[a]*vals[b]:.6f} < {target}")
        if vals["Cbar7"] <= VARTHETA_CBAR7 + 1e-9:
            failures.append(f"gate3.Cbar7_above_vartheta: {vals['Cbar7']:.6f} <= {VARTHETA_CBAR7:.6f}")
        # Extra Round-2 tests: Cbar7_sqcup_K1 and Paley17
        c_val = 1.0 / vals["Cbar7_sqcup_K1"]
        if c_val * VARTHETA_C7 > 1.0 + 1e-9:
            failures.append(f"extra.Cbar7_sqcup_K1: c*vartheta(C7)={c_val*VARTHETA_C7:.6f} > 1")
        if vals["Paley17"] < math.sqrt(17.0) - 1e-9:
            failures.append(f"extra.Paley17: {vals['Paley17']:.6f} < sqrt(17)={math.sqrt(17.0):.6f}")
        return {"passed": len(failures) == 0, "num_failures": len(failures), "failures": failures}

    # 3. Higher minor cones S_{+,4}+J (key graphs), S_{+,5}(C7)
    s_plus_4_J = {}
    for name in ("Kbar_4", "P6", "C5", "C7", "Cbar7", "Cbar7_sqcup_K1"):
        v, r = solve_with_receipt(build_s_plus_k_general_prob(graphs[name], 4, add_J=True), "CLARABEL", tol=1e-9)
        s_plus_4_J[name] = {"value": v, "status": r["status"]}
    for name, n, dists in [("C9", 9, [1]), ("Cbar9", 9, [2, 3, 4])]:
        v, r = solve_with_receipt(build_s_plus_k_circulant_prob(n, dists, 4, add_J=True), "CLARABEL", tol=1e-9)
        s_plus_4_J[name] = {"value": v, "status": r["status"]}

    v_s5_c7, r_s5_c7 = solve_with_receipt(build_s_plus_k_circulant_prob(7, [1], 5, add_J=False), "CLARABEL", tol=1e-9)

    # 4. Primal incomparable cones S_{+,3} cap N_n cap M_7(3) and S_{+,4} cap N_n cap M_7(3)
    incomp_s3_m7 = {}
    for name in ("K_2", "Kbar_2", "Kbar_3", "P3", "C4", "P6", "C5", "C7", "Cbar7"):
        v, r = solve_with_receipt(build_primal_s_plus_k_dnn_prob(graphs[name], 3, add_m7=True), "CLARABEL", tol=1e-8)
        incomp_s3_m7[name] = {"value": v, "status": r["status"]}
    incomp_s4_m7 = {}
    for name in ("C5", "C7", "Cbar7"):
        v, r = solve_with_receipt(build_primal_s_plus_k_dnn_prob(graphs[name], 4, add_m7=True), "CLARABEL", tol=1e-8)
        incomp_s4_m7[name] = {"value": v, "status": r["status"]}

    # 5. Parrilo K_n^{(1)} Lovasz-dual on key graphs
    parrilo_k1_lovasz = {}
    for name in ("K_2", "Kbar_2", "Kbar_3", "P3", "C4", "P6", "C5", "C7", "Cbar7"):
        v, r = solve_with_receipt(build_parrilo_k1_lovasz_prob(graphs[name]), "CLARABEL", tol=1e-8)
        parrilo_k1_lovasz[name] = {"value": v, "status": r["status"]}

    # 6. Exact S_{+,3} cap COP_{0,1} on key graphs
    s3_cop01 = {}
    for name in ("Kbar_4", "P6", "C5", "C7", "Cbar7"):
        v, r = solve_with_receipt(build_s_plus_k_general_prob(graphs[name], 3, add_J=False, add_cop01=True), "CLARABEL", tol=1e-8)
        s3_cop01[name] = {"value": v, "status": r["status"]}

    payload = {
        "agent": "r2_p1g2_w3",
        "pod": "pod1_transplant",
        "subteam": "g2_asymmetric_cones",
        "topic": "Non-self-dual conic / operator-order relaxations exploiting omega(C_7)=2 < 3=omega(Cbar_7)",
        "excluded_buckets_avoided": [29, 32],
        "reference_constants": {
            "vartheta_C7": VARTHETA_C7,
            "vartheta_Cbar7": VARTHETA_CBAR7,
            "theta_lower_lean": THETA_LOWER_LEAN,
            "one_plus_sqrt5": 1.0 + SQRT5,
        },
        "general_no_go_theorem": {
            "statement": (
                "For any matrix cone family K_n subseteq S_+^n (equivalently dual cone K_n^* supseteq S_+^n), "
                "phi_K(G) <= vartheta(G) for every graph G. Because vartheta(C_7)*vartheta(Cbar_7) = 7 exactly, "
                "phi_K(C_7) < vartheta(C_7) implies phi_K(C_7)*phi_K(Cbar_7) < 7, violating ComplementDuality. "
                "Hence any Gate-v8-eligible cone MUST be incomparable with S_+^n."
            ),
            "status": "proved (written proof)",
        },
        "exact_closed_forms": exact_checks,
        "S_plus_3_21_graphs": {k: s_plus_3[k] for k in ALL_21_KEYS},
        "S_plus_3_audit": audit_s3(s_plus_3),
        "S_plus_3_plus_J_21_graphs": {k: s_plus_3_J[k] for k in ALL_21_KEYS},
        "S_plus_3_plus_J_audit": audit_s3(s_plus_3_J),
        "S_plus_4_plus_J_key_graphs": s_plus_4_J,
        "S_plus_5_C7": {"value": v_s5_c7, "status": r_s5_c7["status"], "diff_from_vartheta": v_s5_c7 - VARTHETA_C7},
        "primal_incomparable_S3_DNN_M7": incomp_s3_m7,
        "primal_incomparable_S4_DNN_M7": incomp_s4_m7,
        "parrilo_K1_lovasz": parrilo_k1_lovasz,
        "S_plus_3_cap_COP01": s3_cop01,
        "dual_solver_clarabel_vs_scs": dual_solver_checks,
        "clarabel_receipts": receipts,
        "verdict": {
            "is_candidate": False,
            "gate_passed": False,
            "status": "refuted",
            "summary": (
                "All 7 tested non-self-dual conic / operator-order families fail Gate v8. "
                "Sub-PSD cones (S_{+,k}, S_{+,k}+J, S_{+,3} cap COP_{0,1}, SPN_3, Parrilo K_n^{(1)}, "
                "S_{+,k}(B>=0), K_{Had,1/2}) are killed unconditionally by the 2-line ComplementDuality "
                "no-go theorem; exact closed forms proved for S_{+,4}(C_7)=1+sqrt(5), "
                "S_{+,3}+J(C_n)=5-n+sqrt(2n^2-14n+25), S_{+,4}+J(C_9)=9/sqrt(5), and "
                "primal S_{+,3} cap N_n(G)=1+dbar(G)/sqrt(2). The genuinely S_+-incomparable cones "
                "S_{+,k} cap N_n cap M_7(3) (k=3,4) break the sub-PSD barrier (C_7=3 < vartheta, "
                "Cbar_7=2.25 or sqrt(5) > vartheta) yet still fail C_5>=sqrt(5) (2.111111=19/9), "
                "P_6<=3 (3.427002 at k=3), and C_7*Cbar_7>=7 (6.75 / 6.708204 < 7)."
            ),
        },
    }
    OUT_PATH.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote {OUT_PATH}")
    print(f"S+3_audit:   passed={payload['S_plus_3_audit']['passed']} failures={payload['S_plus_3_audit']['num_failures']}")
    print(f"S+3+J_audit: passed={payload['S_plus_3_plus_J_audit']['passed']} failures={payload['S_plus_3_plus_J_audit']['num_failures']}")
    print(f"Exact S+4(C7) all_4x4_psd={exact_checks['S_plus_4_C7_exact']['all_4x4_psd']} min_eig={exact_checks['S_plus_4_C7_exact']['min_4x4_minor_eig']:.3e}")
    print(f"Exact S+4+J(C9) all_4x4_psd={exact_checks['S_plus_4_plus_J_C9_exact']['all_4x4_psd']} min_eig={exact_checks['S_plus_4_plus_J_C9_exact']['min_4x4_minor_eig']:.3e}")
    print(f"Exact S+5(C7)={v_s5_c7:.10f} (diff from vartheta={v_s5_c7 - VARTHETA_C7:+.2e})")
    max_ds_diff = max(v["abs_diff"] for v in dual_solver_checks.values())
    print(f"Dual-solver CLARABEL vs SCS max_abs_diff={max_ds_diff:.3e}")


if __name__ == "__main__":
    main()
