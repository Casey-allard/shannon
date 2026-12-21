#!/usr/bin/env python3
"""p1c-w2 (Pod 1c, operator spaces / noncommutative Lp): candidate tests and kill ledger.

Runs with numpy/scipy only:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py

Everything printed is one JSON object.  Exact statements vs numerical observations are
labelled in the output and in README.md.
"""
from __future__ import annotations

import json
import math

import numpy as np
from scipy.special import logsumexp

SQRT5 = math.sqrt(5.0)
THETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
THETA_CBAR7 = 7.0 / THETA_C7
THETA_LOWER_LEAN = 3.258840066218353
KEYS = [
    "Kbar_2",
    "Kbar_3",
    "Kbar_4",
    "P3",
    "C4",
    "P6",
    "C9",
    "Pet",
    "C5",
    "C7",
    "Cbar7",
    "C5_sq",
    "C7_sq",
    "C7_x_Cbar7",
]


def cycle(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=float)
    for i in range(n):
        A[i, (i + 1) % n] = 1.0
        A[i, (i - 1) % n] = 1.0
    return A


def edgeless(n: int) -> np.ndarray:
    return np.zeros((n, n), dtype=float)


def path(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=float)
    for i in range(n - 1):
        A[i, i + 1] = A[i + 1, i] = 1.0
    return A


def petersen() -> np.ndarray:
    """Petersen graph = Kneser KG(5,2): 2-subsets of {0..4}, adjacent iff disjoint."""
    verts = [(i, j) for i in range(5) for j in range(i + 1, 5)]
    n = len(verts)
    A = np.zeros((n, n), dtype=float)
    for a, i in enumerate(verts):
        for b, j in enumerate(verts):
            if a < b and set(i).isdisjoint(set(j)):
                A[a, b] = A[b, a] = 1.0
    return A


def complete(n: int) -> np.ndarray:
    return np.ones((n, n), dtype=float) - np.eye(n)


def strong(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    """Strong product adjacency via I + A_{G boxtimes H} = (I + A_G) kron (I + A_H)."""
    n, m = A.shape[0], B.shape[0]
    return np.kron(np.eye(n) + A, np.eye(m) + B) - np.eye(n * m)


def gate_graphs() -> dict[str, np.ndarray]:
    G = {
        "Kbar_2": edgeless(2),
        "Kbar_3": edgeless(3),
        "Kbar_4": edgeless(4),
        "P3": path(3),
        "C4": cycle(4),
        "P6": path(6),
        "C9": cycle(9),
        "Pet": petersen(),
        "C5": cycle(5),
        "C7": cycle(7),
        "Cbar7": 1.0 - np.eye(7) - cycle(7),
    }
    G["C5_sq"] = strong(G["C5"], G["C5"])
    G["C7_sq"] = strong(G["C7"], G["C7"])
    G["C7_x_Cbar7"] = strong(G["C7"], G["Cbar7"])
    return G


def gate_checks(v: dict[str, float]) -> dict:
    checks = {}
    # v4 gate0 known alpha lower bounds
    checks["gate0.known_lower_bound.C5_sq"] = v["C5_sq"] >= 5.0 - 1e-12
    checks["gate0.known_lower_bound.C7"] = v["C7"] >= THETA_LOWER_LEAN - 1e-12
    checks["gate0.known_lower_bound.C7_sq"] = v["C7_sq"] >= 10.0 - 1e-12
    checks["gate0.known_lower_bound.C7_x_Cbar7"] = v["C7_x_Cbar7"] >= 7.0 - 1e-12
    for key, alpha_lb in (("P3", 2.0), ("C4", 2.0), ("P6", 3.0), ("C9", 4.0), ("Pet", 4.0)):
        checks[f"gate0.known_lower_bound.{key}"] = v[key] >= alpha_lb - 1e-12
    for m in (2, 3, 4):
        checks[f"validity.Kbar_{m}"] = v[f"Kbar_{m}"] >= m - 1e-9
    checks["submult.C5_sq"] = v["C5_sq"] <= v["C5"] ** 2 * (1 + 1e-10) + 1e-10
    checks["submult.C7_sq"] = v["C7_sq"] <= v["C7"] ** 2 * (1 + 1e-10) + 1e-10
    checks["submult.C7_x_Cbar7"] = (
        v["C7_x_Cbar7"] <= v["C7"] * v["Cbar7"] * (1 + 1e-10) + 1e-10
    )
    checks["gate2.C5_ge_sqrt5"] = v["C5"] >= SQRT5 - 1e-10
    checks["gate3.C7_lt_vartheta"] = v["C7"] < THETA_C7 - 1e-9
    checks["gate3.Cbar7_gt_vartheta_bar"] = v["Cbar7"] > THETA_CBAR7 + 1e-9
    checks["complement_duality.C7_Cbar7_ge_7"] = v["C7"] * v["Cbar7"] >= 7.0 - 1e-9
    return checks


# ---------------------------------------------------------------------------
# Schatten norms / normalized ratio family
# ---------------------------------------------------------------------------

def schatten_norm(s: np.ndarray, p: float) -> float:
    """||s||_p for nonnegative singular-value vector s (p > 0 or p = inf)."""
    s = s[s > 1e-14]
    if s.size == 0:
        return 0.0
    if math.isinf(p):
        return float(np.max(s))
    return float(math.exp(float(logsumexp(p * np.log(s))) / p))


def psi_ratio(A: np.ndarray, p: float, q: float) -> float:
    """Psi_{p,q}(G) = (||I+A_G||_{S_p}/||I+A_G||_{S_q})^{pq/(q-p)}, 0<p<q<=inf."""
    n = A.shape[0]
    s = np.linalg.svd(np.eye(n) + A, compute_uv=False)
    lp = math.log(schatten_norm(s, p))
    lq = math.log(schatten_norm(s, q))
    if math.isinf(q):
        expo = p
        log_val = expo * (lp - lq)
    else:
        expo = p * q / (q - p)
        log_val = expo * (lp - lq)
    return float(math.exp(log_val))


def psi_values(p: float, q: float, G: dict[str, np.ndarray] | None = None) -> dict[str, float]:
    if G is None:
        G = gate_graphs()
    return {k: psi_ratio(G[k], p, q) for k in KEYS}


def psi_star(A: np.ndarray, p: float, q: float) -> tuple[float, list[int]]:
    """Max over nonempty induced subgraphs: Psi*(G)=max_{S neq empty} Psi(G[S])."""
    n = A.shape[0]
    best = -1.0
    best_idx: list[int] = []
    for mask in range(1, 1 << n):
        idx = [i for i in range(n) if (mask >> i) & 1]
        val = psi_ratio(A[np.ix_(idx, idx)], p, q)
        if val > best:
            best = val
            best_idx = idx
    return float(best), best_idx


def alpha_exact(A: np.ndarray) -> int:
    n = A.shape[0]
    adj = [0] * n
    for i in range(n):
        m = 0
        for j in range(n):
            if A[i, j] > 0.5:
                m |= 1 << j
        adj[i] = m
    best = 0

    def rec(cand: int, size: int) -> None:
        nonlocal best
        if size + cand.bit_count() <= best:
            return
        if cand == 0:
            best = max(best, size)
            return
        v = (cand & -cand).bit_length() - 1
        rec(cand & ~(1 << v) & ~adj[v], size + 1)
        rec(cand & ~(1 << v), size)

    rec((1 << n) - 1, 0)
    return best


def graph_from_edges(n: int, edges: list[tuple[int, int]]) -> np.ndarray:
    A = np.zeros((n, n), dtype=float)
    for i, j in edges:
        A[i, j] = A[j, i] = 1.0
    return A


def cohom_exists(G: np.ndarray, H: np.ndarray) -> bool:
    """Brute-force existence of a co-homomorphism G -> H (homomorphism Gbar -> Hbar)."""
    n, m = G.shape[0], H.shape[0]
    f = [-1] * n

    def rec(t: int) -> bool:
        if t == n:
            return True
        for a in range(m):
            ok = True
            for i in range(t):
                if G[i, t] < 0.5 and (a == f[i] or not (H[f[i], a] < 0.5)):
                    ok = False
                    break
            if ok:
                f[t] = a
                if rec(t + 1):
                    return True
        return False

    return rec(0)


def all_graphs(n: int):
    pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
    for mask in range(1 << len(pairs)):
        A = np.zeros((n, n), dtype=float)
        for k, (i, j) in enumerate(pairs):
            if (mask >> k) & 1:
                A[i, j] = A[j, i] = 1.0
        yield A


# ---------------------------------------------------------------------------
# Other operator-space / noncommutative-Lp candidates
# ---------------------------------------------------------------------------

def nuclear(A: np.ndarray) -> float:
    s = np.linalg.svd(np.eye(A.shape[0]) + A, compute_uv=False)
    return float(np.sum(s))


def gamma2_values(G: dict[str, np.ndarray]) -> dict[str, float]:
    """N * gamma_2(I+A_G); on these abelian Cayley graphs gamma_2 = ||M||_*/N."""
    return {k: float(nuclear(G[k])) for k in KEYS}


def fitting_schatten_p_ge1_values(G: dict[str, np.ndarray], p: float = 2.0) -> dict[str, float]:
    """Exact identity: min_{A fitting (diag 1, zero on non-edges)} ||A||_{S_p}^p = N for p>=1."""
    return {k: float(G[k].shape[0]) for k in KEYS}


def mixed_entrywise(A: np.ndarray, p: float, q: float) -> float:
    """phi_{p,q}(G) = ||I+A_G||_{p,q}^p with ||X||_{p,q}=(sum_i (sum_j |X_ij|^q)^{p/q})^{1/p}."""
    M = np.abs(np.eye(A.shape[0]) + A)
    row_lq = np.sum(M ** q, axis=1) ** (1.0 / q)
    norm = float((np.sum(row_lq ** p)) ** (1.0 / p))
    return float(norm ** p)


def mixed_norm_values(G: dict[str, np.ndarray], p: float, q: float) -> dict[str, float]:
    return {k: mixed_entrywise(G[k], p, q) for k in KEYS}


def n_rank_over_nuclear(A: np.ndarray) -> float:
    n = A.shape[0]
    s = np.linalg.svd(np.eye(n) + A, compute_uv=False)
    return float(n * float(np.sum(s > 1e-12)) / float(np.sum(s)))


def n_logdet_geomean(A: np.ndarray) -> float:
    n = A.shape[0]
    sgn, ld = np.linalg.slogdet(np.eye(n) + A)
    if sgn == 0:
        return 0.0
    return float(math.exp(math.log(n) + ld / n))


def upper_triangular(A: np.ndarray) -> np.ndarray:
    U = np.zeros_like(A)
    n = A.shape[0]
    for i in range(n):
        for j in range(i + 1, n):
            U[i, j] = A[i, j]
    return U


def chiral_triangular_values(G: dict[str, np.ndarray], p: float) -> dict[str, float]:
    """T_G = I_n + strict upper-triangular adjacency in vertex order 0..n-1; ||T_G||_{S_p}^p."""
    vals = {}
    for k in KEYS:
        A = G[k]
        T = np.eye(A.shape[0]) + upper_triangular(A)
        s = np.linalg.svd(T, compute_uv=False)
        s = s[s > 1e-14]
        if math.isinf(p):
            vals[k] = float(np.max(s))
        else:
            vals[k] = float(np.sum(s ** p))
    return vals


def free_cumulants_from_moments(m: list[float]) -> list[float]:
    """One-variable free cumulants kappa_1..kappa_K from moments m_1..m_K (K = len(m))."""
    K = len(m)
    M = [1.0] + list(m)

    def mul(a: list[float], b: list[float]) -> list[float]:
        c = [0.0] * (K + 1)
        for i in range(K + 1):
            if a[i]:
                for j in range(K + 1 - i):
                    c[i + j] += a[i] * b[j]
        return c

    W = [0.0] + M[:K]  # W(z) = z M(z)
    kn = [0.0] * (K + 1)
    for n in range(1, K + 1):
        Wj = [0.0] * (K + 1)
        Wj[0] = 1.0
        tot = [0.0] * (K + 1)
        for j in range(1, n + 1):
            Wj = mul(Wj, W)
            if j < n:
                tot = [tot[i] + kn[j] * Wj[i] for i in range(K + 1)]
        kn[n] = M[n] - tot[n]
    return kn[1:]


def adjacency_moments(A: np.ndarray, K: int = 4) -> list[float]:
    ev = np.linalg.eigvalsh(A)
    n = A.shape[0]
    return [float(np.sum(ev ** k) / n) for k in range(1, K + 1)]


def main() -> int:
    G = gate_graphs()
    out: dict = {
        "agent": "p1c-w2",
        "pod": "pod1_transplant",
        "subteam": "operator_spaces",
        "targets": {
            "sqrt5": SQRT5,
            "vartheta_C7": THETA_C7,
            "vartheta_Cbar7": THETA_CBAR7,
            "note": "Gate-3 threshold for Cbar7 is 7/vartheta(C7)=1+sec(pi/7).",
        },
    }

    # ---------------- Candidate 1: Schatten p/q ratio (gate-loophole kill) ----------------
    p0, q0 = 1.0708, 200.0
    vals_ratio = psi_values(p0, q0, G)
    checks_ratio = gate_checks(vals_ratio)
    # validity falsifiers
    K2uK1 = graph_from_edges(3, [(0, 1)])
    P3 = graph_from_edges(3, [(0, 1), (0, 2)])
    K3uK1 = graph_from_edges(4, [(0, 1), (0, 2), (1, 2)])
    K33 = np.zeros((6, 6))
    K33[:3, 3:] = 1.0
    K33[3:, :3] = 1.0
    falsifiers = {}
    for name, A in [
        ("K2_union_K1", K2uK1),
        ("P3", P3),
        ("K3_union_K1", K3uK1),
        ("K33", K33),
    ]:
        falsifiers[name] = {
            "n_vertices": int(A.shape[0]),
            "n_edges": int(A.sum() // 2),
            "alpha": alpha_exact(A),
            "psi": psi_ratio(A, p0, q0),
            "valid": bool(psi_ratio(A, p0, q0) >= alpha_exact(A) - 1e-12),
            "edges": [(i, j) for i in range(A.shape[0]) for j in range(i + 1, A.shape[0]) if A[i, j] > 0.5],
        }
    # exact Kbar_m = m check
    out["candidates"] = []

    out["candidates"].append(
        {
            "id": "Psi_schatten_ratio_p1.0708_q200",
            "definition": "Psi_{p,q}(G) = (||I+A_G||_{S_p} / ||I+A_G||_{S_q})^{pq/(q-p)}, p=1.0708, q=200.",
            "values": vals_ratio,
            "gate_checks": checks_ratio,
            "all_literal_gate_checks_pass": all(checks_ratio.values()),
            "failed_current_v5_checks": [k for k, ok in checks_ratio.items() if not ok],
            "note_v1_vs_v4": "Under the original 9-key Species-2 gate (v1) all checks passed; the current shared v5 gate adds P3,C4,P6,C9,Pet lower bounds and rejects the candidate on P3,C4,P6 (C9=4.084754>=4 and Pet=4.320506>=4 pass).",
            "complement_duality_product": vals_ratio["C7"] * vals_ratio["Cbar7"],
            "falsifiers": falsifiers,
            "status": "killed (gate loophole: passes literal gate but not a valid upper bound)",
            "reason": "Not co-homomorphism monotone and not >= alpha: alpha(K2_union_K1)=2, Psi=1.4791519.",
            "exact_algebra": [
                "I+A_{G boxtimes H} = (I+A_G) kron (I+A_H); Schatten norms and rank are multiplicative;",
                "Psi_{p,q} is exactly multiplicative for 0<p<q<=inf and equals m on edgeless Kbar_m;",
                "on a direct sum M=J_2 (+) 1 (K2_union_K1), singular values are (2,1), so Psi_{p,inf} -> ((2^p+1)/2^p) = 1+2^{-p} = 1.4791519 < 2 = alpha;",
                "alpha is additive under disjoint union but Psi is not.",
            ],
        }
    )

    # parameter scan around the literal gate-passing window
    scan = []
    for p, q in [(1.0, math.inf), (1.07, 200.0), (1.0708, 200.0), (1.1, 200.0), (1.12, 80.0), (1.2, 25.0), (1.25, 15.0), (1.3, 10.0), (1.5, math.inf)]:
        v = psi_values(p, q, G)
        ch = gate_checks(v)
        scan.append(
            {
                "p": p,
                "q": "inf" if math.isinf(q) else q,
                "C5": v["C5"],
                "C7": v["C7"],
                "Cbar7": v["Cbar7"],
                "C7_times_Cbar7": v["C7"] * v["Cbar7"],
                "literal_gate_pass": all(ch.values()),
                "failed": [k for k, ok in ch.items() if not ok],
                "witness_K2_union_K1": psi_ratio(K2uK1, p, q),
            }
        )
    out["ratio_scan"] = scan

    # ---------------- Candidate 2: induced-subgraph envelope Psi* ----------------
    psi_star_gate = {k: psi_star(G[k], p0, q0)[0] for k in ["Kbar_2", "Kbar_3", "Kbar_4", "C5", "C7", "Cbar7"]}
    # P4 x K2 witness for submultiplicativity failure
    P4 = graph_from_edges(4, [(0, 3), (3, 2), (2, 1)])
    K2 = complete(2)
    p4_val, p4_arg = psi_star(P4, p0, q0)
    k2_val, _ = psi_star(K2, p0, q0)
    prod_val, prod_arg = psi_star(strong(P4, K2), p0, q0)
    # monotonicity under co-homomorphisms on all graphs with <=4 vertices (numerical audit)
    g4 = list(all_graphs(4))
    phi4 = [psi_star(A, p0, q0)[0] for A in g4]
    cohom_viol = 0
    for i, A in enumerate(g4):
        for j, B in enumerate(g4):
            if cohom_exists(A, B) and phi4[i] > phi4[j] + 1e-8:
                cohom_viol += 1
    out["candidates"].append(
        {
            "id": "Psi_star_induced_envelope",
            "definition": "Psi*(G)=max_{nonempty S subset V(G)} Psi_{p,q}(G[S]) at p=1.0708,q=200.",
            "values_gate_subgraphs": psi_star_gate,
            "gate_subgraph_values_equal_psi": all(abs(psi_star_gate[k] - vals_ratio[k]) < 1e-8 for k in psi_star_gate),
            "validity": "guaranteed >= alpha since independent sets induce edgeless graphs and Psi(edgeless_m)=m",
            "cohom_monotonicity_audit_n_le_4": {"graphs": len(g4), "violations": cohom_viol},
            "submultiplicativity": {
                "P4_psi_star": p4_val,
                "P4_attaining_subset": p4_arg,
                "K2_psi_star": k2_val,
                "P4_x_K2_psi_star": prod_val,
                "P4_x_K2_attaining_subset": prod_arg,
                "product_bound": p4_val * k2_val,
                "ratio": prod_val / (p4_val * k2_val),
                "submultiplicative": prod_val <= p4_val * k2_val + 1e-8,
            },
            "status": "killed (valid >= alpha numerically, but fails strong-product submultiplicativity)",
        }
    )

    # ---------------- Candidate 3: operator-space factorization norm gamma_2 ----------------
    vals_gamma2 = gamma2_values(G)
    checks_gamma2 = gate_checks(vals_gamma2)
    out["candidates"].append(
        {
            "id": "N_gamma2_factorization_norm",
            "definition": "Phi_gamma(G) = N * gamma_2(I+A_G), N=|V(G)|; gamma_2 is the Schur-multiplier/factorization norm "
            "min{max_i G_ii : G >= +M, G >= -M}.",
            "values": vals_gamma2,
            "gate_checks": checks_gamma2,
            "failed": [k for k, ok in checks_gamma2.items() if not ok],
            "exact_proof": "For symmetric circulant M, gamma_2(M) = (1/N) sum_k |lambda_k(M)| = ||M||_*/N, so "
            "N*gamma_2(M)=||M||_* >= |Tr M|=N. Achieved by G=Q diag(|lambda|) Q^*.",
            "values_equal_nuclear_norm": {k: nuclear(G[k]) for k in KEYS},
            "status": "killed (Gate3.C7: value = nuclear norm >= N = 7 > vartheta(C7))",
            "closed_bucket_note": "A unitarily invariant operator-space tensor/factorization norm; on vertex-transitive Cayley graphs it collapses to the nuclear norm (cf. Bucket 13 / O(N)-invariant singleton collapse).",
        }
    )

    # ---------------- Candidate 4: Schatten-p fitting (p>=1) ----------------
    vals_fit = fitting_schatten_p_ge1_values(G, 2.0)
    checks_fit = gate_checks(vals_fit)
    out["candidates"].append(
        {
            "id": "Haemers_fitting_Schatten_p_ge1",
            "definition": "phi_p(G)=inf_{A: A_ii=1, A_ij=0 for non-edges} ||A||_{S_p}^p, p>=1.",
            "values": vals_fit,
            "gate_checks": checks_fit,
            "failed": [k for k, ok in checks_fit.items() if not ok],
            "exact_proof": "For every fitting A (diag 1) and p>=1: ||A||_{S_1}>=|Tr A|=N; by Jensen "
            "(1/N) sum sigma_i^p >= ((1/N) sum sigma_i)^p >=1, hence sum sigma_i^p >= N. A=I_N is always fitting and attains N. "
            "So phi_p(G)=N exactly. Multiplicative: N_{G boxtimes H}=N_G N_H.",
            "status": "killed (Gate3.C7: phi=7 > vartheta(C7)); p in (0,1) is closed Bucket 23 (values C5=3.348, C7=5.166).",
        }
    )

    # ---------------- Candidate 5: mixed entrywise operator-space norms ----------------
    mixed_rows = []
    for p, q in [(1.0, 1.0), (1.0, 2.0), (2.0, 1.0), (2.0, 2.0), (0.5, 2.0)]:
        v = mixed_norm_values(G, p, q)
        ch = gate_checks(v)
        mixed_rows.append(
            {
                "p": p,
                "q": q,
                "values": v,
                "gate_checks": ch,
                "failed": [k for k, ok in ch.items() if not ok],
                "lower_bound_N": {k: int(G[k].shape[0]) for k in KEYS},
                "status": "killed (all entries >= N = #vertices; hence C7 >= 7 > vartheta(C7)) for every p,q>0)",
            }
        )
    out["candidates"].append(
        {
            "id": "mixed_entrywise_Lp_q_norms",
            "definition": "phi_{p,q}(G)=||I+A_G||_{p,q}^p, ||X||_{p,q}=(sum_i (sum_j |X_ij|^q)^{p/q})^{1/p}.",
            "exact_proof": "||X kron Y||_{p,q}=||X||_{p,q}||Y||_{p,q}; diag(I+A_G)=1 implies every row l_q norm >=1, "
            "so phi_{p,q}(G)>=N for all p,q>0. On Kbar_m, I_m gives m.",
            "parameter_rows": mixed_rows,
            "status": "killed (Gate3.C7 everywhere: phi >= N >= 7)",
        }
    )

    # ---------------- Candidate 6: N rank / nuclear, and log-det geometric mean ----------------
    vals_rank = {k: n_rank_over_nuclear(G[k]) for k in KEYS}
    checks_rank = gate_checks(vals_rank)
    vals_logdet = {k: n_logdet_geomean(G[k]) for k in KEYS}
    checks_logdet = gate_checks(vals_logdet)
    out["candidates"].append(
        {
            "id": "N_rank_over_nuclear",
            "definition": "Phi(G)=N * rank(I+A_G) / ||I+A_G||_{S_1}.",
            "values": vals_rank,
            "gate_checks": checks_rank,
            "failed": [k for k, ok in checks_rank.items() if not ok],
            "properties": "Exactly multiplicative (rank, nuclear norm and N are multiplicative under Kronecker); equals N on edgeless; equals 1 on complete graphs.",
            "status": "killed (Gate3.C7: 4.800274 > vartheta(C7))",
        }
    )
    out["candidates"].append(
        {
            "id": "N_det_power_geometric_mean",
            "definition": "Phi(G)=N * |det(I+A_G)|^{1/N}.",
            "values": vals_logdet,
            "gate_checks": checks_logdet,
            "failed": [k for k, ok in checks_logdet.items() if not ok],
            "properties": "Exactly multiplicative under Kronecker; equals N on edgeless; also unsound on complete graphs (det J_N=0 for N>1).",
            "status": "killed (Gate3.C7: 8.189516 > vartheta(C7))",
        }
    )

    # ---------------- Candidate 7: chiral triangular non-symmetric normalization ----------------
    chiral_rows = []
    for p in [0.5, 1.0, 2.0]:
        v = chiral_triangular_values(G, p)
        ch = gate_checks(v)
        chiral_rows.append(
            {
                "p": p,
                "values": v,
                "gate_checks": ch,
                "failed": [k for k, ok in ch.items() if not ok],
                "status": "killed (Gate3.C7 and/or submultiplicativity)",
            }
        )
    out["candidates"].append(
        {
            "id": "chiral_upper_triangular_Schatten",
            "definition": "T_G=I_N+U_G where U_G is the strict upper-triangular adjacency in vertex order 0..N-1 (non-transpose-symmetric). "
            "phi_p(G)=||T_G||_{S_p}^p.",
            "rows": chiral_rows,
            "status": "killed: p=1 gives C7=8.74823 > vartheta(C7) and C5_sq=42.27969 > C5^2=38.42094; p=0.5 same failure; p=2 too large.",
            "closed_bucket_note": "Breaks transpose symmetry / Hermiticity of the datum; still fails Gate 3 and is not multiplicative since the lexicographic orientation is not a strong-product tensor orientation.",
        }
    )

    # ---------------- Prior-art closures reported, not re-run ----------------
    out["prior_art_closed_not_rerun"] = {
        "Bucket_3": "Hilbert/PSD/orthogonal representations -> vartheta; numerical radius w(M)=lambda_max((M+M^)/2) symmetrizes to vartheta.",
        "Bucket_4": "Banach contractive l_p projections p!=2 -> disjoint blocks; asymmetric ||A||_{p->q} p>q breaks multiplicativity (Hadamard).",
        "Bucket_13": "Schatten-p pinching p>=1 collapses via operator Jensen; l_p-Bessel p<2 fails gates.",
        "Bucket_15": "Asymmetric l_p->l_q p>q trivializes at I; biorthogonal Lovasz locked to vartheta.",
        "Bucket_23": "Nonconvex Schatten quasi-norm 0<p<1 fitting matrices locked >=3.5 (Weyl + minrank); C5=3.348, C7=5.166.",
        "Bucket_24": "Non-self-dual cone-Bessel / scalar 3-tensor functors; split faces -> fractional clique cover, symmetric self-dual -> vartheta.",
        "Yinan_Li_O_p": "Indefinite-Hermitian S-orthogonal Schatten-p spectrum; on C5,C7,Cbar7 locks numerically at 2.5, 3.5, 2.3333 (Stage 37, Conj 37-C1); not re-run.",
        "Schatten_pinching_tracial": "Stage 29 Thm S29-A2.1 bilinear Schatten-L^p(tau) collapses to |V|/vartheta(Gbar)=vartheta(G).",
        "Haagerup_cb_tripartite": "Cycle 29/30: M_N nuclearity min=max=op norm; non-Hermitian cb/Haagerup collapse to vartheta; OM_d/min tensor collapses; not re-run.",
    }

    # ---------------- Free cumulants non-multiplicativity demonstration ----------------
    fc = {}
    for k in ["C5", "C7", "Cbar7", "C5_sq", "C7_sq"]:
        m = adjacency_moments(G[k], 4)
        fc[k] = {"moments_adjacency": m, "free_cumulants_kappa1_4": free_cumulants_from_moments(m)}
    fc_C5 = fc["C5"]["free_cumulants_kappa1_4"]
    fc_C5sq = fc["C5_sq"]["free_cumulants_kappa1_4"]
    fc_C7 = fc["C7"]["free_cumulants_kappa1_4"]
    out["free_cumulant_check"] = {
        "values": fc,
        "C5_kappa": fc_C5,
        "C5_sq_kappa": fc_C5sq,
        "kappa2_C5_sq_vs_square": [fc_C5sq[1], fc_C5[1] ** 2],
        "kappa4_C5_sq_vs_square": [fc_C5sq[3], fc_C5[3] ** 2],
        "C7_kappa": fc_C7,
        "conclusion": "Voiculescu free cumulants of A_G do not tensor-multiply under strong product; they cannot define a multiplicative invariant (consistent with Stage 29 Thm S29-A2.2).",
    }

    # ---------------- gate summary ----------------
    out["summary"] = {
        "literal_species2_gate_passers_v1_9keys": ["Psi_schatten_ratio_p1.0708_q200 (unsound; K2_union_K1 falsifier)"],
        "literal_species2_gate_passers_current_v5_14keys": [],
        "v5_rejection_of_ratio_candidate": ["gate0.known_lower_bound.P3", "gate0.known_lower_bound.C4", "gate0.known_lower_bound.P6"],
        "genuine_candidates_surviving": [],
        "kill_count": 8,
        "smallest_falsifier": {
            "graph": "K2 disjoint union K1 (3 vertices, one edge)",
            "alpha": 2,
            "Psi_p1.0708_q200": falsifiers["K2_union_K1"]["psi"],
        },
    }
    print(json.dumps(out, indent=2, sort_keys=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
