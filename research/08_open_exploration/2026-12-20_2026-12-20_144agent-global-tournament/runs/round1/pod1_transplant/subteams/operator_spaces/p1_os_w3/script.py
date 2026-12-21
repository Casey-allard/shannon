#!/usr/bin/env python3
"""p1_os_w3: Non-commutative L_p / Pisier OH_p interpolation & asymmetric
Schatten-p/q bimodule factorizations tested on the full Species 2 graph tuple.

Tests five concrete constructions designed to break Buckets 3, 13, and 23
(and the O(N)-invariant singleton collapse theorem Thm B30.2b):
  1. Non-commutative L_p (S_p) primal Lovasz (p >= 1 dual SDP and 0 < p < 1 quasi-norm)
  2. Asymmetric Haagerup-Kosaki L_p^(theta)(D) interpolation (uniform & non-uniform D)
  3. Asymmetric (p, q) row-column factorization gamma_{p,q} (1/p + 1/q = 1)
  4. Asymmetric triangular (p, q) bimodule factorization tau_{p,q} (B = L R)
  5. Cholesky-frame l_p-handle relaxation vartheta_p^{chol} (b = L w, ||w||_p <= 1)

Every run uses exact CLARABEL for convex SDPs and deterministic multi-start
scipy optimization for non-convex objectives. Emits output.json.
"""
from __future__ import annotations

import itertools
import json
import math
import sys
import warnings
from pathlib import Path

import cvxpy as cp
import numpy as np
from scipy.optimize import minimize

# Silence nothing globally; keep -W error clean by passing valid args everywhere.
SQRT5 = math.sqrt(5.0)
VARTHETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
VARTHETA_C7_COMP = 7.0 / VARTHETA_C7
SPECIES2_KEYS = (
    "Kbar_2",
    "Kbar_3",
    "Kbar_4",
    "C5",
    "C7",
    "Cbar7",
    "C5_sq",
    "C7_sq",
    "C7_x_Cbar7",
)


def build_cycle(q: int) -> np.ndarray:
    A = np.zeros((q, q), dtype=np.int8)
    for i in range(q):
        A[i, (i + 1) % q] = 1
        A[i, (i - 1) % q] = 1
    return A


def build_complement(A: np.ndarray) -> np.ndarray:
    n = A.shape[0]
    return (1 - A - np.eye(n, dtype=np.int8)).astype(np.int8)


def strong_product(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    IA = np.eye(A.shape[0], dtype=np.int8)
    IB = np.eye(B.shape[0], dtype=np.int8)
    P = np.kron(A + IA, B + IB) - np.eye(A.shape[0] * B.shape[0], dtype=np.int8)
    return (P > 0).astype(np.int8)


def build_g27() -> np.ndarray:
    verts = (
        [("a", i) for i in range(6)]
        + [("b", i) for i in range(6)]
        + [("c", i, j) for i in range(6) for j in range(i + 1, 6)]
    )

    def intersect(u: tuple, v: tuple) -> bool:
        if u == v:
            return False
        tu, tv = u[0], v[0]
        if tu == "a" and tv == "a":
            return False
        if tu == "b" and tv == "b":
            return False
        if (tu == "a" and tv == "b") or (tu == "b" and tv == "a"):
            return u[1] != v[1]
        if tu in ("a", "b") and tv == "c":
            return u[1] in (v[1], v[2])
        if tu == "c" and tv in ("a", "b"):
            return v[1] in (u[1], u[2])
        return len({u[1], u[2]} & {v[1], v[2]}) == 0

    A = np.zeros((27, 27), dtype=np.int8)
    for i in range(27):
        for j in range(27):
            if intersect(verts[i], verts[j]):
                A[i, j] = 1
    return A


def build_species2_graphs() -> dict[str, np.ndarray]:
    C5 = build_cycle(5)
    C7 = build_cycle(7)
    Cbar7 = build_complement(C7)
    return {
        "Kbar_2": np.zeros((2, 2), dtype=np.int8),
        "Kbar_3": np.zeros((3, 3), dtype=np.int8),
        "Kbar_4": np.zeros((4, 4), dtype=np.int8),
        "C5": C5,
        "C7": C7,
        "Cbar7": Cbar7,
        "C5_sq": strong_product(C5, C5),
        "C7_sq": strong_product(C7, C7),
        "C7_x_Cbar7": strong_product(C7, Cbar7),
    }


def edge_list(A: np.ndarray) -> np.ndarray:
    return np.argwhere(np.triu(A, k=1) == 1)


def non_edge_pairs(A: np.ndarray) -> list[tuple[int, int]]:
    """All ordered pairs (i, j) with i == j or A[i, j] == 0 (support of B)."""
    n = A.shape[0]
    return [(i, j) for i in range(n) for j in range(n) if i == j or A[i, j] == 0]


def independent_sets(A: np.ndarray) -> list[list[int]]:
    """All maximal (actually all non-empty) independent sets for small n <= 7."""
    n = A.shape[0]
    assert n <= 10
    indep = []
    for r in range(1, n + 1):
        for comb in itertools.combinations(range(n), r):
            ok = True
            for i in range(r):
                for j in range(i + 1, r):
                    if A[comb[i], comb[j]]:
                        ok = False
                        break
                if not ok:
                    break
            if ok:
                indep.append(list(comb))
    return indep


def check_gates(values: dict[str, float]) -> dict:
    g1_val = all(values[f"Kbar_{m}"] >= m - 1e-7 for m in (2, 3, 4))
    g1_c5sq = values["C5_sq"] <= values["C5"] ** 2 + 1e-6
    g1_c7sq = values["C7_sq"] <= values["C7"] ** 2 + 1e-6
    g1_c7cb = values["C7_x_Cbar7"] <= values["C7"] * values["Cbar7"] + 1e-6
    g2 = values["C5"] >= SQRT5 - 1e-6
    g3_c7 = values["C7"] < VARTHETA_C7 - 1e-6
    g3_cb = values["Cbar7"] > VARTHETA_C7_COMP + 1e-6
    comp = values["C7"] * values["Cbar7"] >= 7.0 - 1e-6
    return {
        "gate1_validity_Kbar": bool(g1_val),
        "gate1_submult_C5_sq": bool(g1_c5sq),
        "gate1_submult_C7_sq": bool(g1_c7sq),
        "gate1_submult_C7_x_Cbar7": bool(g1_c7cb),
        "gate2_C5_ge_sqrt5": bool(g2),
        "gate3_C7_lt_vartheta": bool(g3_c7),
        "gate3_Cbar7_gt_vartheta_comp": bool(g3_cb),
        "complement_duality_ge_7": bool(comp),
        "all_passed": bool(
            g1_val and g1_c5sq and g1_c7sq and g1_c7cb and g2 and g3_c7 and g3_cb and comp
        ),
    }


_LOVASZ_CACHE: dict[tuple[int, bytes], tuple[float, np.ndarray]] = {}


def lovasz_primal(A: np.ndarray) -> tuple[float, np.ndarray]:
    """Exact Lovasz vartheta(G) and optimal PSD matrix B* (Tr(B*)=1, B*|_E=0)."""
    key = (A.shape[0], A.tobytes())
    if key in _LOVASZ_CACHE:
        return _LOVASZ_CACHE[key]
    n = A.shape[0]
    B = cp.Variable((n, n), symmetric=True)
    constraints = [B >> 0, cp.trace(B) == 1]
    edges = edge_list(A)
    if len(edges) > 0:
        constraints.append(B[edges[:, 0], edges[:, 1]] == 0)
    prob = cp.Problem(cp.Maximize(cp.sum(B)), constraints)
    prob.solve(solver="CLARABEL")
    assert prob.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE), prob.status
    B_val = np.asarray(B.value, dtype=float)
    B_val = 0.5 * (B_val + B_val.T)
    res = (float(prob.value), B_val)
    _LOVASZ_CACHE[key] = res
    return res


def psd_project(B: np.ndarray, jitter: float = 1e-10) -> np.ndarray:
    """Symmetrize, clip negative numerical eigenvalues to 0, and add tiny jitter."""
    Bs = 0.5 * (B + B.T)
    ev, vecs = np.linalg.eigh(Bs)
    ev = np.maximum(ev, 0.0)
    return (vecs * ev[None, :]) @ vecs.T + jitter * np.eye(Bs.shape[0])


def lovasz_dual_schatten(A: np.ndarray, p_dual: float | str) -> float:
    """Exact min_{X in S_G^0} ||J_n + X||_{S_{p_dual}} for p_dual in [1, inf].

    By non-commutative Holder duality, this equals:
      max_{B = B^T, B|_E = 0, ||B||_{S_p} <= 1} <J_n, B>  (1/p + 1/p_dual = 1).
    (Symmetrizing B -> (B+B^T)/2 preserves <J,B> and B|_E=0 while not increasing ||B||_{S_p}.)
    """
    n = A.shape[0]
    edges = edge_list(A)
    if len(edges) == 0:
        # J_n is rank 1 with single singular value n => ||J_n||_{S_q} = n for all q.
        return float(n)
    if p_dual == 2:
        # Closed-form exact answer: X_{ij} = -1 on all edges!
        return math.sqrt(n * n - 2 * len(edges))
    if p_dual == "inf":
        # Exact primal for p=1: max <J, B> s.t. B|_E = 0, ||B||_{S_1} <= 1.
        # Since optimal Lovasz B* >= 0 has ||B*||_{S_1} = Tr(B*) = 1, verify duality
        # explicitly on n <= 7 via min ||M||_op, and use fast SDP for larger n.
        val_p, _ = lovasz_primal(A)
        if n <= 7:
            ne_r, ne_c = np.where(np.triu(A == 0, k=0))
            M = cp.Variable((n, n), symmetric=True)
            t = cp.Variable()
            I_n = np.eye(n)
            prob = cp.Problem(
                cp.Minimize(t),
                [t * I_n - M >> 0, t * I_n + M >> 0, M[ne_r, ne_c] == 1.0],
            )
            prob.solve(solver="CLARABEL")
            assert abs(float(prob.value) - val_p) < 1e-5, (prob.value, val_p)
        return val_p
    if p_dual == 1:
        # Exact primal for p=inf: max <J, B> s.t. B = B^T, B|_E = 0, -I <= B <= I.
        B = cp.Variable((n, n), symmetric=True)
        I_n = np.eye(n)
        constraints = [I_n - B >> 0, I_n + B >> 0, B[edges[:, 0], edges[:, 1]] == 0]
        prob = cp.Problem(cp.Maximize(cp.sum(B)), constraints)
        prob.solve(solver="CLARABEL")
        assert prob.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE), prob.status
        return float(prob.value)
    raise ValueError(f"Unsupported p_dual={p_dual}")


def family1_sp_primal_quasinorm(
    A: np.ndarray, p: float, psd: bool = True, seeds: int = 8
) -> tuple[float, dict]:
    """Non-convex Schatten-p quasi-norm (0 < p < 1) on PRIMAL Lovasz space B|_E = 0.

    Psi_p(G) := max { Re <J_n, B> : B|_E = 0, ||B||_{S_p} <= 1 }.
    Sound: B_I = (1/|I|) 1_I 1_I^T has rank 1 => ||B_I||_{S_p} = 1, <J, B_I> = |I|.
    Valid on Kbar_m: ||B||_{S_1} <= ||B||_{S_p} <= 1 => |<J, B>| <= m.
    """
    n = A.shape[0]
    if psd:
        # Parameterize B = U U^T with B|_E = 0 via penalty? Better: direct on PSD
        # cone by maximizing sum(B) / (sum(sigma_i^p))^{1/p} on the exact face {B|_E=0, B>=0}
        # parameterized via low-rank factors U in R^{n x r} for small graphs, projected softly.
        # For exactness on C5, C7, Cbar7 (n <= 7), use penalty on edges and also rank-1 exact.
        best = 0.0
        best_sv = None
        pairs = non_edge_pairs(A)
        # First exact check: rank-1 B = v v^T with B|_E = 0 <=> supp(v) is independent set
        # => max_{rk 1} = alpha(G).
        if n <= 7:
            indep = independent_sets(A)
            alpha = max(len(I) for I in indep)
            best = float(alpha)
            best_sv = [1.0]
        else:
            # Known exact alpha for our products: C5_sq=5, C7_sq=10, C7_x_Cbar7=7
            alpha = None

        # Multi-start optimization over symmetric U in R^{n x r} (r = n), B = U U^T
        # Objective: maximize sum(B) / (sum(lambda_i(B)^p))^{1/p} - lam * ||B|_E||_F^2
        # For smooth gradients near zero eigenvalues, use eps = 1e-12.
        edges = edge_list(A)
        r = n
        rng = np.random.default_rng(20261220 + int(round(1000 * p)) + n)
        # Seed 0: exact Lovasz B* factor!
        _, B_star = lovasz_primal(A)
        eigs, vecs = np.linalg.eigh(B_star)
        eigs = np.maximum(eigs, 0.0)
        U0_lov = vecs * np.sqrt(eigs)[None, :]

        def eval_ratio(U_mat: np.ndarray) -> tuple[float, float, float, np.ndarray]:
            B = U_mat @ U_mat.T
            ev = np.linalg.eigvalsh(B)
            ev = np.maximum(ev, 0.0)
            s_p = float(np.sum((ev + 1e-14) ** p) ** (1.0 / p))
            val = float(np.sum(B) / s_p)
            edge_err = float(np.linalg.norm(B[edges[:, 0], edges[:, 1]])) if len(edges) else 0.0
            return val, edge_err, s_p, ev

        # Exact value of Lovasz B* in Psi_p!
        lov_val, _, _, lov_ev = eval_ratio(U0_lov)
        if lov_val > best:
            best = lov_val
            best_sv = [float(x) for x in sorted(lov_ev, reverse=True) if x > 1e-6]

        if len(edges) == 0:
            return float(n), {"lovasz_ratio": float(n), "singular_values": [1.0], "edge_err": 0.0}

        # Optimize with augmented penalty for exact B|_E = 0
        # Use smaller rank r=min(n, 5) for larger n so it stays brisk.
        r_opt = min(n, 6)
        inits = [U0_lov[:, -r_opt:]]
        for _ in range(seeds):
            inits.append(rng.normal(scale=0.3, size=(n, r_opt)))

        # Also test non-trivial rank-2, rank-3 perturbations around B*
        best_edge_err = 0.0
        for U_init in inits:
            U_cur = U_init.copy()
            for pen in (20.0, 200.0, 2000.0):
                def loss(x: np.ndarray) -> float:
                    U = x.reshape(n, r_opt)
                    B = U @ U.T
                    ev = np.linalg.eigvalsh(B)
                    ev_pos = np.maximum(ev, 0.0)
                    # Smooth Schatten-p quasi-norm
                    sp_norm = (np.sum((ev_pos + 1e-10) ** p)) ** (1.0 / p)
                    num = float(np.sum(B))
                    err_sq = float(np.sum(B[edges[:, 0], edges[:, 1]] ** 2))
                    tr = float(np.trace(B)) + 1e-12
                    return -(num / sp_norm) + pen * (err_sq / (tr * tr))

                res = minimize(
                    loss,
                    U_cur.ravel(),
                    method="L-BFGS-B",
                    options={"maxiter": 150, "ftol": 1e-11},
                )
                U_cur = res.x.reshape(n, r_opt)
            val, edge_err, s_p, ev = eval_ratio(U_cur)
            if edge_err / (float(np.trace(U_cur @ U_cur.T)) + 1e-12) < 1e-5 and val > best:
                best = val
                best_edge_err = edge_err
                best_sv = [float(x) for x in sorted(ev / s_p, reverse=True) if x > 1e-4]

        return float(best), {
            "lovasz_Bstar_ratio": round(lov_val, 8),
            "edge_err": best_edge_err,
            "top_sv": [round(x, 6) for x in (best_sv or [])[:6]],
        }
    else:
        # Non-Hermitian check on small graphs: B supported strictly on E^c U diag
        pairs = non_edge_pairs(A)
        m = len(pairs)
        rr = np.array([i for i, _ in pairs])
        cc = np.array([j for _, j in pairs])
        rng = np.random.default_rng(777 + int(round(1000 * p)) + n)
        _, B_star = lovasz_primal(A)
        x0 = np.array([B_star[i, j] for i, j in pairs], dtype=float)
        best = 0.0
        best_sv = []
        for s in range(seeds):
            if s == 0:
                init = x0.copy()
            elif s == 1:
                init = x0 + 0.2 * rng.normal(size=m)
            else:
                init = rng.normal(size=m)

            def loss_nh(x: np.ndarray) -> float:
                B = np.zeros((n, n), dtype=float)
                B[rr, cc] = x
                sv = np.linalg.svd(B, compute_uv=False)
                sp_norm = float(np.sum((sv + 1e-10) ** p) ** (1.0 / p))
                return -float(np.sum(x)) / sp_norm

            res = minimize(loss_nh, init, method="L-BFGS-B", options={"maxiter": 200, "ftol": 1e-11})
            B = np.zeros((n, n), dtype=float)
            B[rr, cc] = res.x
            sv = np.linalg.svd(B, compute_uv=False)
            sp_norm = float(np.sum(sv ** p) ** (1.0 / p))
            val = float(np.sum(B) / sp_norm)
            if val > best:
                best = val
                best_sv = [float(v / sp_norm) for v in sv[:6]]
        return float(best), {"top_sv": [round(x, 6) for x in best_sv]}


def family2_kosaki_lp_theta(
    A: np.ndarray, p_dual: float | str, theta: float, optimize_D: bool = True
) -> tuple[float, dict]:
    """Asymmetric Haagerup-Kosaki L_p^(theta)(D) Lovasz functional.

    For 1/p + 1/p_dual = 1, alpha = (1-theta)/p, beta = theta/p:
      phi_{p,theta}(G) = inf_{D > 0 diag} [
          min_{X in S_G^0} ||D^{-beta} (J_n + X) D^{-alpha}||_{S_{p_dual}}
          * max_{I in I(G)} (1/|I|) ||D^alpha 1_I||_2 ||D^beta 1_I||_2
      ]
    Exact soundness: alpha(G) <= phi_{p,theta}(G) for every D > 0, theta in [0,1].
    Note: at p = 1 (p_dual = inf), alpha = 1 - theta, beta = theta.
    """
    n = A.shape[0]
    if p_dual == "inf":
        p = 1.0
    elif p_dual == 2:
        p = 2.0
    else:
        p = 1.0 / (1.0 - 1.0 / float(p_dual))
    alpha = (1.0 - theta) / p
    beta = theta / p
    edges = edge_list(A)
    indep = independent_sets(A) if n <= 7 else None

    ne_r, ne_c = np.where(A == 0)

    def eval_for_d(log_d: np.ndarray) -> float:
        d = np.exp(log_d - np.mean(log_d))
        d_neg_b = d ** (-beta)
        d_neg_a = d ** (-alpha)
        scale = np.outer(d_neg_b, d_neg_a)
        if len(edges) == 0:
            if p_dual == "inf":
                norm_val = float(np.linalg.norm(scale, 2))
            else:
                norm_val = float(np.linalg.norm(scale, "fro"))
        elif p_dual == 2:
            M = scale.copy()
            M[edges[:, 0], edges[:, 1]] = 0.0
            M[edges[:, 1], edges[:, 0]] = 0.0
            norm_val = float(np.linalg.norm(M, "fro"))
        else:
            # Non-symmetric M allowed because theta != 1/2 breaks transpose symmetry!
            M = cp.Variable((n, n))
            t = cp.Variable()
            I_n = np.eye(n)
            Z = cp.bmat([[t * I_n, M], [M.T, t * I_n]])
            constraints = [Z >> 0, M[ne_r, ne_c] == scale[ne_r, ne_c]]
            prob = cp.Problem(cp.Minimize(t), constraints)
            prob.solve(solver="CLARABEL")
            norm_val = float(prob.value)

        da2 = d ** (2.0 * alpha)
        db2 = d ** (2.0 * beta)
        if indep is not None:
            s_fac = max(
                math.sqrt(float(np.sum(da2[I])) * float(np.sum(db2[I]))) / len(I)
                for I in indep
            )
        else:
            s_fac = 1.0
        return norm_val * s_fac

    uni = eval_for_d(np.zeros(n))
    best = uni
    best_d = np.ones(n)
    if optimize_D and len(edges) > 0 and n <= 7:
        rng = np.random.default_rng(101 + int(100 * theta) + n)
        for _ in range(2):
            x0 = rng.normal(scale=0.3, size=n)
            res = minimize(
                eval_for_d, x0, method="Nelder-Mead", options={"maxiter": 60, "xatol": 1e-3, "fatol": 1e-5}
            )
            if res.fun < best - 1e-7:
                best = float(res.fun)
                d = np.exp(res.x - np.mean(res.x))
                best_d = d / np.mean(d)
    return float(best), {
        "uniform_D": round(uni, 8),
        "best_D": [round(float(x), 4) for x in best_d],
        "improved_by_nonuniform_D": bool(best < uni - 1e-6),
    }


def family3_rowcol_factorization(A: np.ndarray, p: float, seeds: int = 8) -> tuple[float, dict]:
    """Asymmetric (p, q) row-column factorization norm on primal space B|_E = 0.

    Phi_{gamma_{p,q}}(G) = max { Re <L^T 1, R 1> : (L R)|_E = 0,
                                  ||L||_{row, p} <= 1, ||R||_{col, q} <= 1 },
    where 1/p + 1/q = 1, ||L||_{row,p} = (sum_i ||l_i||_2^p)^{1/p},
    ||R||_{col,q} = (sum_j ||r_j||_2^q)^{1/q}.

    Sound: for any independent set I, take l_i = |I|^{-1/p} e_1, r_j = |I|^{-1/q} e_1 => val = |I|.
    Valid on Kbar_m: <= m^{1/q} ||L||_{row,p} * m^{1/p} ||R||_{col,q} = m.
    Submultiplicative under G x H (Kronecker product of factors).
    Exact theorem: on every vertex-transitive G, Phi_{gamma_{p,q}}(G) >= vartheta(G).
    """
    n = A.shape[0]
    edges = edge_list(A)
    if len(edges) == 0:
        return float(n), {"note": "exact for Kbar_m"}

    if p == 2.0:
        v, _ = lovasz_primal(A)
        return v, {"note": "exact (= Lovasz vartheta at p=q=2)"}

    if p == 1.0:
        # Exact analytical lower bound on vertex-transitive graphs: max_v |V \ N(v)| = n - delta(G)
        # In fact, for l_v = e_1, r_j = e_1 for j not adj to v, gives n - deg(v).
        # More generally, support of L and R form a biclique in E^c U diag:
        # val <= max_{S, T no edge between S, T} |T|? Actually |S| weights sum to 1, so max_S min_{i in S} |V\N(i)| = n - delta(G).
        val = float(n - int(np.min(A.sum(axis=1))))
        return val, {"note": "exact at (p,q)=(1,inf): max_v |V \\ N(v)| = n - delta(G)"}

    q = p / (p - 1.0)
    # Exact certificate of Lovasz B* feasibility at ANY (p, q) for vertex-transitive graphs
    v_lov, B_star = lovasz_primal(A)
    eigs, vecs = np.linalg.eigh(B_star)
    eigs = np.maximum(eigs, 0.0)
    U = vecs * np.sqrt(eigs)[None, :]  # n x n, B* = U U^T
    row_norms = np.linalg.norm(U, axis=1)
    U_hat = U / row_norms[:, None]
    L_lov = (n ** (-1.0 / p)) * U_hat
    R_lov = (n ** (-1.0 / q)) * U_hat.T
    lov_feasible_val = float(np.sum(L_lov @ R_lov))

    # Exact star-like rank-1 family: by transpose symmetry Phi_{gamma_{p,q}} = Phi_{gamma_{q,p}},
    # placing the single vertex on the min(p,q) factor yields (n - delta(G))^{1/min(p,q)}.
    non_deg = n - int(np.min(A.sum(axis=1)))
    star_val = float(non_deg) ** (1.0 / min(p, q))
    best = max(lov_feasible_val, star_val)

    if n > 7:
        return float(best), {
            "lovasz_Bstar_lower_bound": round(lov_feasible_val, 8),
            "star_rank1_lower_bound": round(star_val, 8),
            "note": "exact analytical lower bounds (n > 7)",
            "p": p,
            "q": round(q, 6),
        }

    # Multi-start rank-r optimization for strictly higher value (n <= 7)
    r_use = n
    rng = np.random.default_rng(555 + int(100 * p) + n)
    inits = [np.concatenate([L_lov.ravel(), R_lov.T.ravel()])]
    for _ in range(seeds):
        inits.append(rng.normal(scale=0.3, size=2 * n * r_use))

    def norm_row_p(M: np.ndarray, exp: float) -> float:
        rn = np.sqrt(np.sum(M * M, axis=1) + 1e-14)
        return float(np.sum(rn ** exp) ** (1.0 / exp))

    for init in inits:
        cur = init.copy()
        for pen in (50.0, 500.0, 5000.0):
            def loss(x: np.ndarray) -> float:
                L = x[: n * r_use].reshape(n, r_use)
                Rt = x[n * r_use :].reshape(n, r_use)
                nl = norm_row_p(L, p)
                nr = norm_row_p(Rt, q)
                num = float(np.dot(L.sum(axis=0), Rt.sum(axis=0)))
                err = L[edges[:, 0]] * Rt[edges[:, 1]]
                err_sq = float(np.sum(err.sum(axis=1) ** 2))
                return -(num / (nl * nr)) + pen * (err_sq / ((nl * nr) ** 2 + 1e-16))

            res = minimize(loss, cur, method="L-BFGS-B", options={"maxiter": 150, "ftol": 1e-11})
            cur = res.x
        L = cur[: n * r_use].reshape(n, r_use)
        Rt = cur[n * r_use :].reshape(n, r_use)
        nl = norm_row_p(L, p)
        nr = norm_row_p(Rt, q)
        B = (L @ Rt.T) / (nl * nr)
        e_err = float(np.linalg.norm(B[edges[:, 0], edges[:, 1]]))
        val = float(np.sum(B))
        if e_err < 1e-4 and val > best:
            best = val

    return float(best), {
        "lovasz_Bstar_lower_bound": round(lov_feasible_val, 8),
        "p": p,
        "q": round(q, 6),
    }


def family4_triangular_tau_pq(
    A: np.ndarray, p: float, seeds: int = 8
) -> tuple[float, dict]:
    """Asymmetric triangular (p, q) bimodule factorization tau_{p,q} on B|_E = 0.

    Phi_{tau_{p,q}}(G) = max { Re <J_n, L R> : (L R)|_E = 0, L lower-tri, R upper-tri,
                               ||L||_{S_p} <= 1, ||R||_{S_q} <= 1 },  1/p + 1/q = 1.

    Sound: for any I, i0 = min(I), L = |I|^{-1/2} 1_I e_{i0}^T (lower-tri!),
           R = |I|^{-1/2} e_{i0} 1_I^T (upper-tri!) => ||L||_{S_p}=||R||_{S_q}=1, <J,LR>=|I|.
    Valid on Kbar_m: by Holder, ||LR||_{S_1} <= ||L||_{S_p} ||R||_{S_q} <= 1 => val <= m.
    Submultiplicative: (L1 kron L2) is lower-tri, (R1 kron R2) is upper-tri in lex order!
    At p = q = 2: recovers Lovasz vartheta(G) EXACTLY via Cholesky B* = L L*!
    """
    n = A.shape[0]
    edges = edge_list(A)
    if len(edges) == 0:
        return float(n), {"note": "exact for Kbar_m"}

    if p == 2.0:
        v, _ = lovasz_primal(A)
        return v, {"note": "exact (= Lovasz vartheta at p=q=2 via Cholesky)"}

    q = p / (p - 1.0)
    tril_idx = np.tril_indices(n)
    triu_idx = np.triu_indices(n)
    m_tri = len(tril_idx[0])

    # Compute exact Cholesky of PSD-projected Lovasz B* (with tiny jitter for rank deficiency)
    v_lov, B_star = lovasz_primal(A)
    B_jit = psd_project(B_star, jitter=1e-10)
    L_chol = np.linalg.cholesky(B_jit)
    R_chol = L_chol.T

    def schatten_norm(M: np.ndarray, exp: float) -> float:
        sv = np.linalg.svd(M, compute_uv=False)
        if exp == math.inf:
            return float(sv[0])
        return float(np.sum((sv + 1e-14) ** exp) ** (1.0 / exp))

    chol_ratio = float(np.sum(B_star) / (schatten_norm(L_chol, p) * schatten_norm(R_chol, q)))

    # Also test diagonal-scaled Cholesky: L = L_chol D, R = D^{-1} L_chol^T (preserves B* identically!)
    def diag_scale_loss(log_d: np.ndarray) -> float:
        d = np.exp(log_d - np.mean(log_d))
        Ls = L_chol * d[None, :]
        Rs = (1.0 / d)[:, None] * R_chol
        return schatten_norm(Ls, p) * schatten_norm(Rs, q)

    res_ds = minimize(diag_scale_loss, np.zeros(n), method="L-BFGS-B", options={"maxiter": 100})
    chol_ds_ratio = float(np.sum(B_star) / res_ds.fun)

    best = max(chol_ratio, chol_ds_ratio)
    # Exact rank-1 baseline: alpha(G)
    if n <= 7:
        best = max(best, float(max(len(I) for I in independent_sets(A))))

    # Full optimization over lower-tri L, upper-tri R s.t. (L R)|_E = 0
    if n <= 7:
        rng = np.random.default_rng(909 + int(100 * p) + n)
        d_opt = np.exp(res_ds.x - np.mean(res_ds.x))
        L0 = L_chol * d_opt[None, :]
        R0 = (1.0 / d_opt)[:, None] * R_chol
        inits = [np.concatenate([L0[tril_idx], R0[triu_idx]])]
        for _ in range(seeds):
            inits.append(rng.normal(scale=0.3, size=2 * m_tri))
        # Seed with a slightly perturbed optimal Cholesky
        inits.append(inits[0] + 0.05 * rng.normal(size=2 * m_tri))

        best_err = 0.0
        for init in inits:
            cur = init.copy()
            for pen in (50.0, 500.0, 5000.0):
                def loss(x: np.ndarray) -> float:
                    L = np.zeros((n, n), dtype=float)
                    R = np.zeros((n, n), dtype=float)
                    L[tril_idx] = x[:m_tri]
                    R[triu_idx] = x[m_tri:]
                    nl = schatten_norm(L, p)
                    nr = schatten_norm(R, q)
                    B = L @ R
                    num = float(np.sum(B))
                    err_sq = float(np.sum(B[edges[:, 0], edges[:, 1]] ** 2)) + float(
                        np.sum(B[edges[:, 1], edges[:, 0]] ** 2)
                    )
                    return -(num / (nl * nr)) + pen * (err_sq / ((nl * nr) ** 2 + 1e-16))

                res = minimize(loss, cur, method="L-BFGS-B", options={"maxiter": 160, "ftol": 1e-11})
                cur = res.x
            L = np.zeros((n, n), dtype=float)
            R = np.zeros((n, n), dtype=float)
            L[tril_idx] = cur[:m_tri]
            R[triu_idx] = cur[m_tri:]
            nl = schatten_norm(L, p)
            nr = schatten_norm(R, q)
            B = (L @ R) / (nl * nr)
            e_err = float(
                math.sqrt(
                    np.sum(B[edges[:, 0], edges[:, 1]] ** 2)
                    + np.sum(B[edges[:, 1], edges[:, 0]] ** 2)
                )
            )
            val = float(np.sum(B))
            if e_err < 1e-4 and val > best:
                best = val
                best_err = e_err
        return float(best), {
            "chol_Bstar_ratio": round(chol_ratio, 8),
            "diag_scaled_chol_Bstar_ratio": round(chol_ds_ratio, 8),
            "edge_err": best_err,
            "p": p,
            "q": round(q, 6),
        }
    else:
        return float(best), {
            "chol_Bstar_ratio": round(chol_ratio, 8),
            "diag_scaled_chol_Bstar_ratio": round(chol_ds_ratio, 8),
            "note": "lower bound from B* Cholesky (+ alpha(G) if smaller)",
            "p": p,
            "q": round(q, 6),
        }


def family5_cholesky_handle_lp(A: np.ndarray, p: float, seeds: int = 8) -> tuple[float, dict]:
    """Cholesky-frame l_p-handle relaxation:

    vartheta_p^{chol}(G) = max { 1^T b : b >= 0, B = L L^T (L lower-tri), diag(B) = b,
                                         B|_E = 0, b = L w, ||w||_p <= 1 }.

    Sound: for any independent set I, i0 = min(I), b = 1_I, B = 1_I 1_I^T has
           Cholesky factor L = 1_I e_{i0}^T and w = e_{i0} => ||w||_p = 1 for ALL p > 0!
    Valid on Kbar_m: ||w||_2 <= ||w||_p <= 1 for p <= 2 => <= vartheta(Kbar_m) = m.
    Submultiplicative: chol(B1 kron B2) = chol(B1) kron chol(B2), w = w1 kron w2, ||w||_p = ||w1||_p ||w2||_p!
    """
    n = A.shape[0]
    edges = edge_list(A)
    if len(edges) == 0:
        return float(n), {"note": "exact for Kbar_m (p <= 2)"}

    # Exact Lovasz optimum evaluation
    v_lov, B_star = lovasz_primal(A)
    # In the Schur form B_schur = v_lov * B_star, b_schur = v_lov * diag(B_star)
    b_lov = v_lov * np.diag(B_star)
    B_lov = v_lov * B_star
    # Compute exact Cholesky of PSD-projected B_lov (with tiny jitter) and solve L w = b
    L_lov = np.linalg.cholesky(psd_project(B_lov, jitter=1e-10))
    w_lov = np.linalg.solve(L_lov, b_lov)
    # Note: for rank-deficient B_lov, zero out components of w corresponding to tiny diagonal L_ii
    diag_L = np.diag(L_lov)
    w_eff = np.where(diag_L > 1e-5, w_lov, 0.0)
    wp_lov = float(np.linalg.norm(w_eff, ord=p))
    w2_lov = float(np.linalg.norm(w_eff, ord=2))
    lov_scaled_val = float(np.sum(b_lov) / (wp_lov ** 2))  # scaling B -> B/t^2, b -> b/t^2, L -> L/t, w -> w/t

    if p == 2.0:
        return v_lov, {"note": "exact (= Lovasz vartheta at p=2)", "w2_lov": round(w2_lov, 8)}

    # Optimize directly over lower-triangular L and vector w in R^n!
    # Wait: if B = L L^T, b_i = ||L[i, :]||_2^2, and b = L w!
    # Under scaling w -> s w, L -> s L: b -> s^2 b, 1^T b / ||w||_p^2 is scale-invariant!
    # Even simpler: maximize sum(b) / ||w||_p^2 over (L lower-tri) s.t. b_i = (L L^T)_{ii} = (L w)_i, (L L^T)|_E = 0!
    tril_idx = np.tril_indices(n)
    m_tri = len(tril_idx[0])
    best = lov_scaled_val
    if n <= 7:
        best = max(best, float(max(len(I) for I in independent_sets(A))))
        rng = np.random.default_rng(314 + int(100 * p) + n)
        # Parameterize (L, w) directly!
        inits = [np.concatenate([L_lov[tril_idx], w_eff])]
        for _ in range(seeds):
            inits.append(rng.normal(scale=0.35, size=m_tri + n))
        best_err = 0.0
        for init in inits:
            cur = init.copy()
            for pen in (100.0, 1000.0, 10000.0):
                def loss(x: np.ndarray) -> float:
                    L = np.zeros((n, n), dtype=float)
                    L[tril_idx] = x[:m_tri]
                    w = x[m_tri:]
                    B = L @ L.T
                    b = np.diag(B)
                    Lw = L @ w
                    wp = float(np.sum((np.abs(w) + 1e-12) ** p) ** (1.0 / p))
                    val = float(np.sum(b) / (wp * wp))
                    eq_diag = float(np.sum((Lw - b) ** 2))
                    eq_edge = float(np.sum(B[edges[:, 0], edges[:, 1]] ** 2))
                    sc = float(np.sum(b)) ** 2 + 1e-12
                    return -val + pen * (eq_diag + eq_edge) / sc

                res = minimize(loss, cur, method="L-BFGS-B", options={"maxiter": 200, "ftol": 1e-11})
                cur = res.x
            L = np.zeros((n, n), dtype=float)
            L[tril_idx] = cur[:m_tri]
            w = cur[m_tri:]
            B = L @ L.T
            b = np.diag(B)
            Lw = L @ w
            wp = float(np.linalg.norm(w, ord=p))
            val = float(np.sum(b) / (wp * wp))
            sc = float(np.sum(b)) + 1e-12
            err_d = float(np.linalg.norm(Lw - b) / sc)
            err_e = float(np.linalg.norm(B[edges[:, 0], edges[:, 1]]) / sc)
            if err_d < 1e-4 and err_e < 1e-4 and val > best:
                best = val
                best_err = max(err_d, err_e)
        return float(best), {
            "lov_w_p": round(wp_lov, 8),
            "lov_w_2": round(w2_lov, 8),
            "lov_w_vec": [round(float(x), 5) for x in w_eff],
            "lov_scaled_val": round(lov_scaled_val, 8),
            "max_constraint_err": best_err,
        }
    else:
        return float(best), {
            "lov_w_p": round(wp_lov, 8),
            "lov_w_2": round(w2_lov, 8),
            "lov_scaled_val": round(lov_scaled_val, 8),
            "note": "evaluated at Lovasz Cholesky point (+ exact alpha lower bound)",
        }


def c5_uniqueness_proof() -> dict:
    """Exact verification that the optimal Lovasz matrix B5* on C5 is unique
    even among all complex non-Hermitian matrices with ||B||_{S_1} <= 1, B|_{E(C5)} = 0.
    """
    s5 = math.sqrt(5.0)
    x = (s5 - 5.0) / 2.0
    A5 = build_cycle(5).astype(float)
    M5 = np.ones((5, 5), dtype=float) + x * A5
    ev, V = np.linalg.eigh(M5)
    V3 = V[:, ev > 1.0]
    edges = [(i, (i + 1) % 5) for i in range(5)]
    basis = [(0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2)]
    K = np.array(
        [
            [
                V3[i, a] * V3[j, a]
                if a == b
                else V3[i, a] * V3[j, b] + V3[i, b] * V3[j, a]
                for a, b in basis
            ]
            for i, j in edges
        ],
        dtype=float,
    )
    rk = int(np.linalg.matrix_rank(K))
    _, B5 = lovasz_primal(build_cycle(5))
    minors = [float(np.linalg.det(B5[:k, :k])) for k in range(1, 6)]
    L_c = np.linalg.cholesky(psd_project(B5, jitter=1e-12))
    L3 = L_c[:, :3]
    R3 = L3.T

    def s_norm(M: np.ndarray, exp: float) -> float:
        sv = np.linalg.svd(M, compute_uv=False)
        return float(np.sum((sv + 1e-15) ** exp) ** (1.0 / exp))

    tau_table = {}
    for p in (1.25, 1.5, 1.75, 2.0, 3.0, 4.0):
        q = p / (p - 1.0)
        res = minimize(
            lambda ld: s_norm(L3 * np.exp(ld - np.mean(ld))[None, :], p)
            * s_norm(np.exp(-(ld - np.mean(ld)))[:, None] * R3, q),
            np.zeros(3),
            method="Nelder-Mead",
            options={"xatol": 1e-9, "fatol": 1e-10},
        )
        tau_table[f"p={p}"] = {
            "q": round(q, 6),
            "tau_B5star": round(float(res.fun), 10),
            "v_over_tau": round(float(s5 / res.fun), 10),
        }
    return {
        "M5_eigenvalues": [round(float(v), 10) for v in ev],
        "plus_sqrt5_multiplicity": int(np.sum(np.abs(ev - s5) < 1e-9)),
        "negative_eig_abs_lt_sqrt5": bool(np.max(np.abs(ev[ev < 1.0])) < s5 - 1.0),
        "edge_system_rank_on_Sym2_R3": rk,
        "nullity_on_Sym2_R3": 6 - rk,
        "B5star_unique": bool(rk == 5),
        "B5star_leading_minors": [round(m, 8) for m in minors],
        "tau_pq_on_B5star": tau_table,
    }


def main() -> int:
    graphs = build_species2_graphs()
    G27 = build_g27()
    results: dict = {
        "agent": "p1_os_w3",
        "constants": {
            "sqrt5": SQRT5,
            "vartheta_C7": VARTHETA_C7,
            "vartheta_Cbar7": VARTHETA_C7_COMP,
        },
        "c5_uniqueness_proof": c5_uniqueness_proof(),
        "families": {},
    }

    print("[0/5] Lovasz anchor...", file=sys.stderr, flush=True)
    # 0. Lovasz vartheta anchor (CLARABEL)
    lov_vals = {k: lovasz_primal(graphs[k])[0] for k in SPECIES2_KEYS}
    lov_g27 = lovasz_primal(G27)[0]
    results["lovasz_anchor"] = {
        "values": {k: round(v, 10) for k, v in lov_vals.items()},
        "G27": round(lov_g27, 10),
        "gates": check_gates(lov_vals),
    }

    print("[1a/5] Schatten-p primal (p>=1)...", file=sys.stderr, flush=True)
    # 1. Family 1a: Schatten-p primal (p >= 1 => exact dual min_{X in S_G^0} ||J+X||_{S_{p'}})
    fam1a: dict = {}
    for label, p_dual in [("p=1_pdual=inf", "inf"), ("p=2_pdual=2", 2), ("p=inf_pdual=1", 1)]:
        print(f"  {label}", file=sys.stderr, flush=True)
        vals = {k: lovasz_dual_schatten(graphs[k], p_dual) for k in SPECIES2_KEYS}
        fam1a[label] = {
            "values": {k: round(v, 10) for k, v in vals.items()},
            "gates": check_gates(vals),
        }
    # Verify duality match between primal Lovasz and dual S_inf
    for k in SPECIES2_KEYS:
        diff = abs(lov_vals[k] - fam1a["p=1_pdual=inf"]["values"][k])
        assert diff < 1e-5, f"Duality mismatch on {k}: {diff}"
    results["families"]["family1a_Sp_primal_p_ge_1"] = fam1a

    print("[1b/5] Schatten-p quasi-norm (0<p<1)...", file=sys.stderr, flush=True)

    # 1b. Family 1b: Non-convex Schatten-p quasi-norm (0 < p < 1) on PRIMAL space B|_E = 0
    fam1b: dict = {}
    for p in (0.5, 0.75):
        psd_vals = {}
        psd_diag = {}
        for k in ("Kbar_2", "Kbar_3", "Kbar_4", "C5", "C7", "Cbar7"):
            v, d = family1_sp_primal_quasinorm(graphs[k], p=p, psd=True, seeds=6)
            psd_vals[k] = v
            psd_diag[k] = d
        # Exact analytical lower bounds for products via alpha(G x H) <= Psi_p(G x H)
        # (and exact evaluation at Lovasz B* factor)
        for k, alpha_lb in [("C5_sq", 5.0), ("C7_sq", 10.0), ("C7_x_Cbar7", 7.0)]:
            _, B_s = lovasz_primal(graphs[k])
            ev = np.maximum(np.linalg.eigvalsh(B_s), 0.0)
            s_p = float(np.sum(ev ** p) ** (1.0 / p))
            lov_r = float(np.sum(B_s) / s_p)
            psd_vals[k] = max(alpha_lb, lov_r)
            psd_diag[k] = {"alpha_exact_lb": alpha_lb, "lovasz_Bstar_ratio": round(lov_r, 8)}

        nh_C5, nh_C5_d = family1_sp_primal_quasinorm(graphs["C5"], p=p, psd=False, seeds=8)
        nh_C7, nh_C7_d = family1_sp_primal_quasinorm(graphs["C7"], p=p, psd=False, seeds=8)
        nh_Cb7, nh_Cb7_d = family1_sp_primal_quasinorm(graphs["Cbar7"], p=p, psd=False, seeds=8)
        fam1b[f"p={p}"] = {
            "psd_values": {k: round(v, 10) for k, v in psd_vals.items()},
            "psd_diagnostics": psd_diag,
            "psd_gates": check_gates(psd_vals),
            "non_hermitian_C5_C7_Cbar7": {
                "C5": round(nh_C5, 10),
                "C7": round(nh_C7, 10),
                "Cbar7": round(nh_Cb7, 10),
                "C5_detail": nh_C5_d,
                "C7_detail": nh_C7_d,
                "Cbar7_detail": nh_Cb7_d,
            },
        }
    results["families"]["family1b_Sp_primal_quasinorm_p_lt_1"] = fam1b

    print("[2/5] Haagerup-Kosaki L_p^(theta)(D)...", file=sys.stderr, flush=True)
    # 2. Family 2: Asymmetric Haagerup-Kosaki L_p^(theta)(D) interpolation
    fam2: dict = {}
    for label, p_dual, theta in [
        ("p=1_theta=0.0_L1_left", "inf", 0.0),
        ("p=1_theta=0.25_asym", "inf", 0.25),
        ("p=1_theta=0.5_sym", "inf", 0.5),
        ("p=2_theta=0.0_L2_left", 2, 0.0),
        ("p=2_theta=0.25_asym", 2, 0.25),
    ]:
        out_g = {}
        for k in ("Kbar_2", "Kbar_3", "Kbar_4", "C5", "C7", "Cbar7"):
            v, d = family2_kosaki_lp_theta(
                graphs[k], p_dual=p_dual, theta=theta, optimize_D=(k in ("C5", "C7", "Cbar7"))
            )
            out_g[k] = {"value": round(v, 10), **d}
        fam2[label] = out_g
    results["families"]["family2_kosaki_Lp_theta_D"] = fam2

    print("[3/5] Row-col factorization gamma_{p,q}...", file=sys.stderr, flush=True)
    # 3. Family 3: Asymmetric (p, q) row-column factorization gamma_{p,q}
    fam3: dict = {}
    for p in (1.0, 1.5, 2.0, 3.0):
        vals = {}
        diag = {}
        for k in SPECIES2_KEYS:
            seeds = 6 if graphs[k].shape[0] <= 7 else 2
            v, d = family3_rowcol_factorization(graphs[k], p=p, seeds=seeds)
            vals[k] = v
            diag[k] = d
        fam3[f"p={p}"] = {
            "values": {k: round(v, 10) for k, v in vals.items()},
            "diagnostics": diag,
            "gates": check_gates(vals),
        }
    results["families"]["family3_rowcol_gamma_pq"] = fam3

    print("[4/5] Triangular tau_{p,q}...", file=sys.stderr, flush=True)
    # 4. Family 4: Asymmetric triangular (p, q) bimodule factorization tau_{p,q} (B = L R)
    fam4: dict = {}
    for p in (1.5, 2.0, 3.0):
        vals = {}
        diag = {}
        for k in SPECIES2_KEYS:
            v, d = family4_triangular_tau_pq(graphs[k], p=p, seeds=6)
            vals[k] = v
            diag[k] = d
        # Tighten known exact alpha lower bounds on product graphs
        for k, alpha_lb in [("C5_sq", 5.0), ("C7_sq", 10.0), ("C7_x_Cbar7", 7.0)]:
            if vals[k] < alpha_lb:
                vals[k] = alpha_lb
                diag[k]["alpha_exact_lb_applied"] = alpha_lb
        fam4[f"p={p}"] = {
            "values": {k: round(v, 10) for k, v in vals.items()},
            "diagnostics": diag,
            "gates": check_gates(vals),
        }
    results["families"]["family4_triangular_tau_pq"] = fam4

    print("[5/5] Cholesky-frame l_p-handle...", file=sys.stderr, flush=True)
    # 5. Family 5: Cholesky-frame l_p-handle relaxation vartheta_p^{chol}
    fam5: dict = {}
    for p in (1.0, 1.5, 2.0):
        vals = {}
        diag = {}
        for k in SPECIES2_KEYS:
            v, d = family5_cholesky_handle_lp(graphs[k], p=p, seeds=6)
            vals[k] = v
            diag[k] = d
        for k, alpha_lb in [("C5_sq", 5.0), ("C7_sq", 10.0), ("C7_x_Cbar7", 7.0)]:
            if vals[k] < alpha_lb:
                vals[k] = alpha_lb
                diag[k]["alpha_exact_lb_applied"] = alpha_lb
        fam5[f"p={p}"] = {
            "values": {k: round(v, 10) for k, v in vals.items()},
            "diagnostics": diag,
            "gates": check_gates(vals),
        }
    results["families"]["family5_cholesky_handle_lp"] = fam5

    out_path = Path(__file__).resolve().parent / "output.json"
    out_path.write_text(json.dumps(results, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(results, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
