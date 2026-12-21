#!/usr/bin/env python3
"""Complete reproducible audit of ordered (non-S_3-symmetrized) degree-3
max-over-factorizations gauge corners for p2_w09 (pod2_vrana).

Tests all 7 ordered degree-3 branches against Bucket 6's diagonal-positivity vs
slot-misalignment dichotomy and the 3-Gate Vrana filter:
  1. A1_strict_P12_3: strict clique-supported T - J_3 in P_{12;3} (infeasible
     on every non-complete graph by diagonal-positivity horn).
  2. A2_zsum_P12_3: zero-sum off-clique diagonal relaxation in P_{12;3}
     (= alpha on Kbar_2..4, C5, C7, Cbar7; explicit I_5 subset C5^{box 2}
     ordered-Kronecker failure witness: +585 vs -45).
  3. C1_dual_Kcap / C1_primal_split3: dual pair (K_cap, C_split3) where
     C_split3 = P_{12;3} + P_{13;2} + P_{23;1} + R_+^{n^3}. Zero slot
     misalignment on K_cap, exact primal-dual match on base graphs, exact
     ordered-Kronecker non-closure witness for C_split3 on x=(0,1,1,0), and
     all 9 Species-2 keys via Cayley translation-reduced CLARABEL SDP.
  4. P12_bool: single ordered slice P_{12;3} cap R_+^{n^3} with Boolean
     marginal Z_{iik}=Z_{iki}=Z_{kii} on all 9 Species-2 keys.
  5. B1_op_I3: max-over-3-mode flattening spectral norm^{2/3} on I_3-fitting
     Cayley tensors (base graphs + exact mixed edge/non-edge feasibility
     failure on C5^{box 2}).
  6. B2_nuc_C3: max-over-3-mode flattening nuclear norm on C_3-fitting tensors
     (= n on Kbar_2..4, C5, C7, Cbar7; exact interlacing proof for all p > 0
     giving >= minrk_R(G) and asymptotically >= H_f^R(G) = 3.5, Bucket 23).
  7. Free_3partite_SOS: exact 1-line proof forcing T_{ijk} >= 0 entrywise
     (Bucket 1 collapse).

Writes complete JSON receipt to output.json in the same directory.
"""
from __future__ import annotations

import json
import math
import time
import warnings
from pathlib import Path

import cvxpy as cp
import numpy as np
import scipy.sparse as sp

SQRT5 = math.sqrt(5.0)
VARTHETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
VARTHETA_C7_COMP = 7.0 / VARTHETA_C7


def cycle(q: int) -> np.ndarray:
    A = np.zeros((q, q), dtype=int)
    for i in range(q):
        A[i, (i + 1) % q] = 1
        A[i, (i - 1) % q] = 1
    return A


def complement(A: np.ndarray) -> np.ndarray:
    n = A.shape[0]
    return (1 - A - np.eye(n, dtype=int)).astype(int)


def kbar(m: int) -> np.ndarray:
    return np.zeros((m, m), dtype=int)


def strong_product(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    nA, nB = A.shape[0], B.shape[0]
    P = np.kron(A + np.eye(nA, dtype=int), B + np.eye(nB, dtype=int)) - np.eye(nA * nB, dtype=int)
    return (P > 0).astype(int)


def is_indep_triple(A: np.ndarray, i: int, j: int, k: int) -> bool:
    return (A[i, j] == 0) and (A[j, k] == 0) and (A[i, k] == 0)


def is_clique_triple(A: np.ndarray, i: int, j: int, k: int) -> bool:
    return ((i == j or A[i, j] == 1) and (j == k or A[j, k] == 1) and (i == k or A[i, k] == 1))


def _solve_quiet(prob: cp.Problem) -> None:
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)


def _sub_and_neg(dims: tuple[int, ...]) -> tuple[np.ndarray, np.ndarray]:
    if len(dims) == 1:
        m = dims[0]
        sub = np.fromfunction(lambda a, b: (a - b) % m, (m, m), dtype=int)
        return sub, sub[0, :]
    m1, m2 = dims
    n = m1 * m2
    idx = np.arange(n)
    i1, i2 = divmod(idx, m2)
    sub = ((i1[:, None] - i1[None, :]) % m1) * m2 + ((i2[:, None] - i2[None, :]) % m2)
    return sub, sub[0, :]


def check_a1_strict_clique_p12(A: np.ndarray) -> dict:
    """Branch 1: Check non-edge diagonal-positivity obstruction (T - J_3)_{iij} = -1 < 0."""
    n = A.shape[0]
    for i in range(n):
        for j in range(n):
            if i != j and A[i, j] == 0:
                return {
                    "feasible": False,
                    "witness_nonedge": [i, j],
                    "forced_diagonal_entry": -1.0,
                    "reason": "(T - J_3)_{i,i,j} = 0 - 1 = -1 < 0 violates PSD of slice j",
                }
    return {"feasible": True}


def solve_a2_zsum_p12(A: np.ndarray) -> dict:
    """Branch 2: Ordered P_{12;3} primal with zero-sum off-clique relaxation."""
    n = A.shape[0]
    t = cp.Variable()
    S3 = [cp.Variable((n, n), symmetric=True) for _ in range(n)]
    cons = [S3[k] >> 0 for k in range(n)]
    for i in range(n):
        cons.append(S3[i][i, i] == t - 1)
    for i in range(n):
        for j in range(n):
            if i != j and A[i, j] == 0:
                cons.append(S3[j][i, i] + 2 * S3[i][i, j] == -3)
    for i in range(n):
        for j in range(i + 1, n):
            for k in range(j + 1, n):
                if not (A[i, j] and A[j, k] and A[i, k]):
                    cons.append(2 * (S3[k][i, j] + S3[j][i, k] + S3[i][j, k]) == -6)
    prob = cp.Problem(cp.Minimize(t), cons)
    _solve_quiet(prob)
    t_val = float(prob.value)
    T = np.zeros((n, n, n), dtype=float)
    for k in range(n):
        T[:, :, k] = S3[k].value
    diag_vals = [float(T[i, i, j]) for i in range(n) for j in range(n) if i != j and A[i, j] == 0]
    off_vals = [float(T[i, j, i]) for i in range(n) for j in range(n) if i != j and A[i, j] == 0]
    return {
        "status": prob.status,
        "t": t_val,
        "value": math.sqrt(max(0.0, t_val)),
        "off_clique_diag_min": min(diag_vals) if diag_vals else 0.0,
        "off_clique_offdiag_min": min(off_vals) if off_vals else 0.0,
        "tensor": T,
    }


def witness_a2_kronecker_failure(T_c5: np.ndarray, t_c5: float) -> dict:
    """Evaluate exact ordered Kronecker product T_C5 otimes_ord T_C5 on I_5 subset C5^{box 2}."""
    I5 = [(u, (2 * u) % 5) for u in range(5)]
    c5 = cycle(5)
    c5_sq = strong_product(c5, c5)
    verts = [u * 5 + v for (u, v) in I5]
    # Verify I5 is a true independent set of C5^{box 2}
    sub_adj = c5_sq[np.ix_(verts, verts)]
    assert int(np.triu(sub_adj, k=1).sum()) == 0
    # Compute sum_{p,q,r in I5} (T otimes_ord T)_{p,q,r} = sum_{p,q,r in I5} T[p1,q1,r1] * T[p2,q2,r2]
    total_sum = 0.0
    diag_sum = 0.0
    pair_sum = 0.0
    distinct_sum = 0.0
    for p in I5:
        for q in I5:
            for r in I5:
                val = float(T_c5[p[0], q[0], r[0]] * T_c5[p[1], q[1], r[1]])
                total_sum += val
                if p == q == r:
                    diag_sum += val
                elif p == q or q == r or p == r:
                    pair_sum += val
                else:
                    distinct_sum += val
    expected_if_sound = (t_c5 ** 2) * len(I5) - (len(I5) ** 3)
    return {
        "I5": [list(pt) for pt in I5],
        "t_c5": t_c5,
        "diagonal_sum": diag_sum,
        "pair_cross_term_sum": pair_sum,
        "distinct_triple_sum": distinct_sum,
        "total_eval_on_I5": total_sum,
        "expected_if_sound_t2_I_minus_I3": expected_if_sound,
        "excess_above_expected": total_sum - expected_if_sound,
        "breaks_soundness": bool(total_sum >= 0.0 and expected_if_sound < 0.0),
    }


def witness_c_split3_nonclosure() -> dict:
    """Explicit 1-line witness: R in P_{12;3}, Q in P_{13;2} => <R otimes_ord Q, x^{otimes 3}> < 0."""
    M = np.array([[1.0, -1.0], [-1.0, 1.0]])
    e0 = np.array([1.0, 0.0])
    # R_{i,j,k} = M_{i,j} * e0_k in P_{12;3}
    R = np.einsum("ij,k->ijk", M, e0)
    # Q_{a,b,c} = M_{a,c} * e0_b in P_{13;2}
    Q = np.einsum("ac,b->abc", M, e0)
    # Check both factors are PSD in their respective slices
    assert np.all(np.linalg.eigvalsh(R[:, :, 0]) >= -1e-12)
    assert np.all(np.linalg.eigvalsh(R[:, :, 1]) >= -1e-12)
    assert np.all(np.linalg.eigvalsh(Q[:, 0, :]) >= -1e-12)
    assert np.all(np.linalg.eigvalsh(Q[:, 1, :]) >= -1e-12)
    # Evaluate on x = (0, 1, 1, 0) in R_+^4 (supported on independent set {(0,1),(1,0)} of Kbar_2^{box 2})
    x = np.array([0.0, 1.0, 1.0, 0.0])
    X = x.reshape(2, 2)
    # sum_{i,j,k,a,b,c} R_{ijk} Q_{abc} X_{ia} X_{jb} X_{kc}
    val = float(np.einsum("ijk,abc,ia,jb,kc->", R, Q, X, X, X))
    return {
        "x_vector": x.tolist(),
        "eval_R_otimes_Q_at_x": val,
        "analytic_formula": "(x00-x10)*(x00-x01)*(x00-x01-x10+x11) = (-1)*(-1)*(-2) = -2",
        "in_copositive_3": bool(val >= 0.0),
    }


def solve_c1_primal_split3(A: np.ndarray) -> dict:
    """Branch 3 primal: C_split3 = P_{12;3} + P_{13;2} + P_{23;1} + R_+^{n^3}, strict C=0 off C_3(G)."""
    n = A.shape[0]
    t = cp.Variable()
    P3 = [cp.Variable((n, n), symmetric=True) for _ in range(n)]
    P2 = [cp.Variable((n, n), symmetric=True) for _ in range(n)]
    P1 = [cp.Variable((n, n), symmetric=True) for _ in range(n)]
    Rp = cp.Variable((n * n, n), nonneg=True)
    cons = [P3[k] >> 0 for k in range(n)] + [P2[j] >> 0 for j in range(n)] + [P1[i] >> 0 for i in range(n)]
    for i in range(n):
        for j in range(n):
            for k in range(n):
                expr = P3[k][i, j] + P2[j][i, k] + P1[i][j, k] + Rp[i * n + j, k]
                if i == j == k:
                    cons.append(expr == t - 1)
                elif not is_clique_triple(A, i, j, k):
                    cons.append(expr == -1)
    prob = cp.Problem(cp.Minimize(t), cons)
    _solve_quiet(prob)
    return {
        "status": prob.status,
        "t": float(prob.value),
        "value": math.sqrt(max(0.0, float(prob.value))),
    }


def solve_kcap_cayley(A: np.ndarray, dims: tuple[int, ...], single_slot_bool: bool = False) -> dict:
    """Exact translation-reduced K_cap (Branch 3 dual) or P12_bool (Branch 4)."""
    t0 = time.monotonic()
    n = A.shape[0]
    sub, neg = _sub_and_neg(dims)
    act = [v for v in range(n) if A[0, v] == 0]
    m = len(act)
    pos = {v: r for r, v in enumerate(act)}

    pair_to_var: dict[tuple[int, int], int] = {}
    pairs: list[tuple[int, int]] = []
    for r, a in enumerate(act):
        for c in range(r, m):
            if A[a, act[c]] == 0:
                pair_to_var[(r, c)] = len(pairs)
                pairs.append((r, c))
    num_vars = len(pairs)
    z = cp.Variable(num_vars, nonneg=True)

    def build_map(entries: list[tuple[int, int, int]]) -> sp.csc_matrix:
        rows = [r * m + c for (r, c, _) in entries]
        cols = [v for (_, _, v) in entries]
        return sp.csc_matrix(([1.0] * len(entries), (rows, cols)), shape=(m * m, num_vars))

    e0: list[tuple[int, int, int]] = []
    for r, c in pairs:
        v = pair_to_var[(r, c)]
        e0.append((r, c, v))
        if r != c:
            e0.append((c, r, v))
    P0 = build_map(e0)
    S0 = cp.reshape(P0 @ z, (m, m), order="C")
    diag0 = pair_to_var[(pos[0], pos[0])]
    w = np.array([1.0 if r == c else 2.0 for (r, c) in pairs])
    cons = [z[diag0] == 1.0 / n, S0 >> 0]

    if single_slot_bool:
        for r, a in enumerate(act):
            if a != 0:
                v_diag = pair_to_var[(r, r)]
                p0 = pos[0]
                key = (p0, r) if p0 <= r else (r, p0)
                if key in pair_to_var:
                    cons.append(z[v_diag] == z[pair_to_var[key]])
                else:
                    cons.append(z[v_diag] == 0)
    else:
        e2: list[tuple[int, int, int]] = []
        for ra, a in enumerate(act):
            for rc, c in enumerate(act):
                ac = int(sub[a, c])
                nc = int(neg[c])
                if ac in pos and nc in pos:
                    pa, pn = pos[ac], pos[nc]
                    key = (pa, pn) if pa <= pn else (pn, pa)
                    if key in pair_to_var:
                        e2.append((ra, rc, pair_to_var[key]))
        P2 = build_map(e2)
        M2 = cp.reshape(P2 @ z, (m, m), order="C")
        cons += [M2 == M2.T, M2 >> 0]

    prob = cp.Problem(cp.Maximize(n * (w @ z)), cons)
    _solve_quiet(prob)
    val = math.sqrt(max(0.0, float(prob.value)))
    return {
        "status": prob.status,
        "obj": float(prob.value),
        "value": val,
        "runtime_s": round(time.monotonic() - t0, 4),
    }


def solve_b2_nuc_c3(A: np.ndarray) -> dict:
    """Branch 6: min max_pi ||T_pi||_{S_1} s.t. supp(T) subset C_3(G), T_{iii}=1."""
    n = A.shape[0]
    triples = [
        (i, j, k)
        for i in range(n)
        for j in range(n)
        for k in range(n)
        if is_clique_triple(A, i, j, k)
    ]
    idx = {t: r for r, t in enumerate(triples)}
    x = cp.Variable(len(triples))
    cons = [x[idx[(i, i, i)]] == 1 for i in range(n)]

    def make_flat(mode: int) -> cp.Expression:
        rows = []
        for a in range(n):
            for b in range(n):
                row = []
                for c in range(n):
                    key = (a, b, c) if mode == 0 else ((a, c, b) if mode == 1 else (c, a, b))
                    row.append(x[idx[key]] if key in idx else 0.0)
                rows.append(row)
        return cp.bmat(rows)

    u = cp.Variable()
    for mode in (0, 1, 2):
        cons.append(cp.norm(make_flat(mode), "nuc") <= u)
    prob = cp.Problem(cp.Minimize(u), cons)
    _solve_quiet(prob)
    return {"status": prob.status, "value": float(prob.value), "n": n}


def solve_b1_op_small(A: np.ndarray) -> dict:
    """Branch 5: min max_pi ||T_pi||_op^{2/3} s.t. T_{ijk}=1 on I_3(G), free elsewhere."""
    n = A.shape[0]
    F = cp.Variable((n, n))
    sub = np.fromfunction(lambda a, b: (a - b) % n, (n, n), dtype=int)
    fixed = np.zeros((n, n), dtype=bool)
    for a in range(n):
        for b in range(n):
            if is_indep_triple(A, a, b, 0):
                fixed[a, b] = True
    M1 = cp.bmat([[F[sub[a, c], sub[b, c]] for c in range(n)] for a in range(n) for b in range(n)])
    M2 = cp.bmat([[F[sub[a, b], sub[c, b]] for b in range(n)] for a in range(n) for c in range(n)])
    M3 = cp.bmat([[F[sub[c, a], sub[b, a]] for a in range(n)] for b in range(n) for c in range(n)])
    u = cp.Variable(nonneg=True)
    prob = cp.Problem(
        cp.Minimize(u),
        [F[fixed] == 1.0, cp.norm(M1, 2) <= u, cp.norm(M2, 2) <= u, cp.norm(M3, 2) <= u],
    )
    _solve_quiet(prob)
    return {
        "status": prob.status,
        "op_norm": float(prob.value),
        "value": float(prob.value) ** (2.0 / 3.0),
        "F": F.value,
    }


def witness_b1_feasibility_failure(F_c5: np.ndarray) -> dict:
    """Verify T_C5 otimes_ord T_C5 fails to equal 1 on an independent triple of C5^{box 2}."""
    # In C5, (0, 0, 1) is an edge triple (free entry F_c5[0, 0] vs F_c5[0, 1] -> wait: (i, j, k)=(0, 1, 0) -> (i-k, j-k)=(0, 1)).
    # In C5^{box 2}, take p=(0, 0), q=(1, 2), r=(0, 0):
    #   coord 1: (0, 1, 0) is an edge in C5!
    #   coord 2: (0, 2, 0) is a non-edge in C5!
    # Therefore {p, q, r} is an INDEPENDENT triple in C5^{box 2}!
    # Value of T_C5 otimes_ord T_C5 at (p, q, r) is F_c5[0, 1] * F_c5[0, 2]!
    v1 = float(F_c5[0, 1])
    v2 = float(F_c5[0, 2])
    prod = v1 * v2
    return {
        "triple_in_C5_sq": [[0, 0], [1, 2], [0, 0]],
        "is_independent_in_C5_sq": True,
        "T_C5_on_edge_triple_0_1_0": v1,
        "T_C5_on_nonedge_triple_0_2_0": v2,
        "product_entry": prod,
        "required_value": 1.0,
        "violates_feasibility": bool(abs(prod - 1.0) > 1e-3),
    }


def check_gates(vals: dict[str, float]) -> dict:
    return {
        "gate1_Kbar": all(vals[f"Kbar_{m}"] >= m - 1e-9 for m in (2, 3, 4)),
        "gate1_C5_sq_submult": vals["C5_sq"] <= vals["C5"] ** 2 + 1e-9,
        "gate1_C7_sq_submult": vals["C7_sq"] <= vals["C7"] ** 2 + 1e-9,
        "gate1_C7_x_Cbar7_submult": vals["C7_x_Cbar7"] <= vals["C7"] * vals["Cbar7"] + 1e-9,
        "gate2_C5_ge_sqrt5": vals["C5"] >= SQRT5 - 1e-9,
        "gate3_C7_lt_vartheta": vals["C7"] < VARTHETA_C7,
        "gate3_Cbar7_gt_vartheta": vals["Cbar7"] > VARTHETA_C7_COMP,
        "complement_duality_ge_7": vals["C7"] * vals["Cbar7"] >= 7.0 - 1e-9,
    }


def main() -> int:
    c5 = cycle(5)
    c7 = cycle(7)
    cbar7 = complement(c7)
    base_cases = [
        ("Kbar_2", kbar(2), (2,)),
        ("Kbar_3", kbar(3), (3,)),
        ("Kbar_4", kbar(4), (4,)),
        ("C5", c5, (5,)),
        ("C7", c7, (7,)),
        ("Cbar7", cbar7, (7,)),
    ]
    all_cases = base_cases + [
        ("C5_sq", strong_product(c5, c5), (5, 5)),
        ("C7_sq", strong_product(c7, c7), (7, 7)),
        ("C7_x_Cbar7", strong_product(c7, cbar7), (7, 7)),
    ]

    out: dict = {
        "agent": "p2_w09",
        "pod": "pod2_vrana",
        "constants": {
            "sqrt5": SQRT5,
            "vartheta_C7": VARTHETA_C7,
            "vartheta_Cbar7": VARTHETA_C7_COMP,
        },
        "branches": {},
    }

    # Branch 1: Strict clique-supported P_{12;3}
    out["branches"]["A1_strict_clique_P12_3"] = {
        name: check_a1_strict_clique_p12(A) for name, A, _ in base_cases
    }

    # Branch 2: Zero-sum off-clique P_{12;3} + explicit I_5 witness
    a2_res = {}
    a2_c5 = None
    for name, A, _ in base_cases:
        r = solve_a2_zsum_p12(A)
        if name == "C5":
            a2_c5 = r
        r_clean = {k: v for k, v in r.items() if k != "tensor"}
        a2_res[name] = r_clean
    out["branches"]["A2_zsum_P12_3"] = {
        "base_graphs": a2_res,
        "kronecker_failure_witness_C5_sq": witness_a2_kronecker_failure(a2_c5["tensor"], a2_c5["t"]),
    }

    # Branch 3: C_split3 primal vs K_cap dual (all 9 Species-2 keys) + non-closure witness
    c1_primal = {name: solve_c1_primal_split3(A) for name, A, _ in base_cases}
    c1_dual = {name: solve_kcap_cayley(A, dims, single_slot_bool=False) for name, A, dims in all_cases}
    c1_vals = {name: c1_dual[name]["value"] for name, _, _ in all_cases}
    out["branches"]["C1_Kcap_vs_C_split3"] = {
        "primal_base": c1_primal,
        "dual_all_9_keys": c1_dual,
        "values": c1_vals,
        "gates": check_gates(c1_vals),
        "C_split3_nonclosure_witness": witness_c_split3_nonclosure(),
    }

    # Branch 4: P12_bool (single ordered slice + Boolean marginal) on all 9 Species-2 keys
    p12_bool = {name: solve_kcap_cayley(A, dims, single_slot_bool=True) for name, A, dims in all_cases}
    p12_vals = {name: p12_bool[name]["value"] for name, _, _ in all_cases}
    out["branches"]["P12_bool"] = {
        "all_9_keys": p12_bool,
        "values": p12_vals,
        "gates": check_gates(p12_vals),
    }

    # Branch 5: B1_op on base graphs + feasibility failure witness
    b1_res = {}
    f_c5 = None
    for name, A, _ in base_cases:
        r = solve_b1_op_small(A)
        if name == "C5":
            f_c5 = r["F"]
        b1_res[name] = {k: v for k, v in r.items() if k != "F"}
    out["branches"]["B1_op_I3"] = {
        "base_graphs": b1_res,
        "kronecker_feasibility_witness_C5_sq": witness_b1_feasibility_failure(f_c5),
    }

    # Branch 6: B2_nuc on base graphs + analytic proof note
    b2_res = {name: solve_b2_nuc_c3(A) for name, A, _ in base_cases}
    out["branches"]["B2_nuc_C3"] = {
        "base_graphs": b2_res,
        "all_p_lower_bound": "For all p > 0 and any C_3(G)-fitting T with T_{iii}=1, interlacing onto M_{ik}=T_{iik} gives ||T_{(12;3)}||_{S_p}^p >= ||M||_{S_p}^p >= rank(M) >= minrk_R(G) (asymptotically >= H_f^R(G) = 3.5 > vartheta(C_7), Bucket 23). For p=1, ||T_pi||_{S_1} >= Tr(M) = n identically.",
    }

    # Branch 7: Free 3-partite ordered SOS
    out["branches"]["Free_3partite_SOS"] = {
        "verdict": "killed (collapses to Bucket 1)",
        "proof": "sum T_{ijk} (y^(1)_i y^(2)_j y^(3)_k)^2 >= 0 for all y^(1),y^(2),y^(3) in R^n implies T_{ijk} >= 0 entrywise (evaluate at e_i, e_j, e_k), yielding bar_chi_f(C_7) = 3.5.",
    }

    out_path = Path(__file__).resolve().with_name("output.json")
    out_path.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({
        "wrote": str(out_path),
        "C1_Kcap_values": c1_vals,
        "C1_Kcap_gates": out["branches"]["C1_Kcap_vs_C_split3"]["gates"],
        "P12_bool_values": p12_vals,
        "A2_witness_breaks_soundness": out["branches"]["A2_zsum_P12_3"]["kronecker_failure_witness_C5_sq"]["breaks_soundness"],
        "C_split3_witness_val": out["branches"]["C1_Kcap_vs_C_split3"]["C_split3_nonclosure_witness"]["eval_R_otimes_Q_at_x"],
        "B1_feasibility_violation": out["branches"]["B1_op_I3"]["kronecker_feasibility_witness_C5_sq"]["product_entry"],
    }, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
