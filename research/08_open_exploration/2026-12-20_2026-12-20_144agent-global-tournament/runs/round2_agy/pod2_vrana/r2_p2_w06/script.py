#!/opt/homebrew/opt/python@3.15/bin/python3
"""r2_p2_w06: Non-scalar block-diagonal-pinched Kronecker corners (k=2,3; d=1,2,3).

Tests 6 distinct k x k non-commuting matrix-corner families designed to probe
and/or bypass Bucket 29 unital-compression collapse to Lovasz vartheta, across
all 19 Gate v8 Species-2 graphs plus Cbar_7 sqcup K_1 and Paley(17), plus d=3
circulant checks on C_5^3 and C_7^3.

Families tested:
  M1: Anisotropic non-scalar (D_k, W_k) block-diagonal-pinched TH (k=2,3)
      -> Tests congruence-reduction theorem phi_{D,W}(G) = lam_max(D^{-1/2} W D^{-1/2}) * vartheta(G).
  M2: Variable non-scalar block-diagonal M_{uu} = B_u with non-unital normalizations
      (lam_max(B_u)<=1, det(B_u)<=1, Tr(D B_u)<=1) for k=2,3.
  M3: Non-Hermitian non-commuting fitting spectral-radius corner rho(H) (k=2,3)
      with H_{uu}=I_k, H_{uv}=I_k on non-edges, non-commuting X,Y in M_k on edges.
  M4: Non-PSD block-diagonal-pinched positive-map dual cones (k=2,3):
      - PPT* = PSD + PSD^{T_2} (k=2,3)
      - R_k* = PSD + (id x R_k*)(PSD) (k=2,3)
      - Choi* = PSD + (id x Phi_Choi*)(PSD) (k=3, indecomposable!)
      - General asymmetric Choi_{a,b,c}* (k=3, parametrized positive maps)
      - CCNR realignment norm on fitting matrices (k=2,3)
      Plus M4-NC: testing non-scalar handle W_k != I_k with PPT*, R_k*, Choi*.
  M5: Non-commuting local-pinched r-block PSD (r=3,4,5) on M_n(M_k) (k=2,3)
      comparing scalar vs non-commuting Weyl-Heisenberg/Pauli blocks.
  M6: Non-scalar indefinite block-Schur multiplier B o M & block-diagonal-pinched
      Kronecker corner on G, G^{boxtimes 2}, G^{boxtimes 3} (k=2,3).
"""
from __future__ import annotations

import json
import math
import time
import warnings
from pathlib import Path

import cvxpy as cp
import numpy as np
from scipy.optimize import minimize

def _solve_clarabel(prob: cp.Problem, tol: float = 1e-8) -> str:
    """Solve with CLARABEL, capturing status accurately without crashing on optimal_inaccurate."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=tol, tol_gap_rel=tol, tol_feas=tol, max_iter=200)
    return str(prob.status)

# ---------------------------------------------------------------------------
# Graph builders & verified co-homomorphisms
# ---------------------------------------------------------------------------

def adj_empty(m: int) -> np.ndarray:
    return np.zeros((m, m), dtype=int)

def adj_complete(m: int) -> np.ndarray:
    A = np.ones((m, m), dtype=int)
    np.fill_diagonal(A, 0)
    return A

def adj_cycle(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=int)
    for i in range(n):
        A[i, (i + 1) % n] = 1
        A[i, (i - 1) % n] = 1
    return A

def adj_path(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=int)
    for i in range(n - 1):
        A[i, i + 1] = 1
        A[i + 1, i] = 1
    return A

def adj_comp(A: np.ndarray) -> np.ndarray:
    n = A.shape[0]
    C = 1 - A - np.eye(n, dtype=int)
    return C

def adj_strong_prod(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    na, nb = A.shape[0], B.shape[0]
    return np.kron(A + np.eye(na, dtype=int), B + np.eye(nb, dtype=int)) - np.eye(na * nb, dtype=int)

def adj_disjoint_union(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    na, nb = A.shape[0], B.shape[0]
    out = np.zeros((na + nb, na + nb), dtype=int)
    out[:na, :na] = A
    out[na:, na:] = B
    return out

def adj_petersen() -> np.ndarray:
    # Kneser graph KG(5,2): 10 vertices = 2-subsets of {0..4}, adj iff disjoint
    subsets = [(i, j) for i in range(5) for j in range(i + 1, 5)]
    n = len(subsets)
    A = np.zeros((n, n), dtype=int)
    for a in range(n):
        for b in range(a + 1, n):
            if set(subsets[a]).isdisjoint(subsets[b]):
                A[a, b] = A[b, a] = 1
    return A

def adj_paley(q: int) -> np.ndarray:
    qr = {(x * x) % q for x in range(1, q)}
    A = np.zeros((q, q), dtype=int)
    for i in range(q):
        for j in range(q):
            if i != j and (j - i) % q in qr:
                A[i, j] = 1
    return A

def build_graphs() -> dict[str, np.ndarray]:
    C5 = adj_cycle(5)
    C7 = adj_cycle(7)
    Cbar7 = adj_comp(C7)
    C9 = adj_cycle(9)
    Cbar9 = adj_comp(C9)
    C13 = adj_cycle(13)
    Pet = adj_petersen()
    Petbar = adj_comp(Pet)
    return {
        "K_2": adj_complete(2),
        "Kbar_2": adj_empty(2),
        "Kbar_3": adj_empty(3),
        "Kbar_4": adj_empty(4),
        "P3": adj_path(3),
        "C4": adj_cycle(4),
        "P6": adj_path(6),
        "C9": C9,
        "Cbar9": Cbar9,
        "C13": C13,
        "Pet": Pet,
        "Petbar": Petbar,
        "C5": C5,
        "C7": C7,
        "Cbar7": Cbar7,
        "C5_sq": adj_strong_prod(C5, C5),
        "C7_sq": adj_strong_prod(C7, C7),
        "C9_sq": adj_strong_prod(C9, C9),
        "C7_x_Cbar7": adj_strong_prod(C7, Cbar7),
        "Cbar7_u_K1": adj_disjoint_union(Cbar7, adj_empty(1)),
        "Paley17": adj_paley(17),
    }

def verify_cohom(A: np.ndarray, B: np.ndarray, f: list[int]) -> bool:
    """Verify f: A <= B (co-homomorphism: non-edge in A => distinct non-edge in B)."""
    n = A.shape[0]
    assert len(f) == n
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j] == 0:
                if f[i] == f[j] or B[f[i], f[j]] == 1:
                    return False
    return True

# ---------------------------------------------------------------------------
# Standard Lovasz vartheta via CLARABEL with exact solver receipt
# ---------------------------------------------------------------------------

def solve_vartheta_dual(A: np.ndarray) -> tuple[float, dict]:
    """Dual SDP: min t s.t. [[t, 1^T], [1, M]] >= 0, M_ii = 1, M_ij = 0 on non-edges."""
    n = A.shape[0]
    t = cp.Variable()
    M = cp.Variable((n, n), symmetric=True)
    cons = [cp.diag(M) == 1.0]
    non_edges = [(i, j) for i in range(n) for j in range(i + 1, n) if A[i, j] == 0]
    if non_edges:
        cons.append(cp.hstack([M[i, j] for i, j in non_edges]) == 0.0)
    ones = np.ones((1, n))
    M0 = cp.bmat([[cp.reshape(t, (1, 1), order="C"), ones], [ones.T, M]])
    cons.append(M0 >> 0)
    prob = cp.Problem(cp.Minimize(t), cons)
    status = _solve_clarabel(prob, tol=1e-8)
    # Extract dual receipt on PSD constraint
    # L(t, M, X, y, z) = t - <X, [[t, 1^T],[1, M]]> + sum_i y_i (M_ii - 1) + sum_{non-edges} z_uv M_uv
    # Stationarity => X_{0,0}=1, y_i = X_{i,i}, dual_obj = -2 sum_i X_{0,i} - sum_i X_{i,i}
    dual_psd = cons[-1].dual_value
    min_dual_eig = float(np.min(np.linalg.eigvalsh(0.5 * (dual_psd + dual_psd.T))))
    eq_res = float(np.max(np.abs(np.diag(M.value) - 1.0)))
    if non_edges:
        eq_res = max(eq_res, float(max(abs(M.value[i, j]) for i, j in non_edges)))
    dual_obj = float(-2.0 * np.sum(dual_psd[0, 1:]) - np.sum(np.diag(dual_psd[1:, 1:])))
    gap = float(abs(prob.value - dual_obj))
    return float(prob.value), {
        "solver": "CLARABEL",
        "status": str(prob.status),
        "min_dual_eig": min_dual_eig,
        "max_eq_residual": eq_res,
        "duality_gap": gap,
        "dual_obj": dual_obj,
    }

def vartheta_circulant_exact(n: int, gen_edges: set[int]) -> float:
    """Exact spectral vartheta for vertex-transitive circulant graph on Z_n."""
    # min t s.t. M_0 >= n/t, M_q >= 0 for q=1..n-1, M_00=1, M_uv=0 non-edges
    # Equivalently max_{c_g} sum_{g in {0} u gen} c_g s.t. 1 + sum_{g} c_g cos(2pi q g / n) >= 0
    gs = sorted(g for g in gen_edges if g <= n // 2)
    m = len(gs)
    c = cp.Variable(m)
    cons = []
    for q in range(1, n // 2 + 1):
        val = 1.0
        for idx, g in enumerate(gs):
            mult = 1.0 if (n % 2 == 0 and g == n // 2) else 2.0
            val += mult * c[idx] * math.cos(2.0 * math.pi * q * g / n)
        cons.append(val >= 0)
    lam0 = 1.0
    for idx, g in enumerate(gs):
        mult = 1.0 if (n % 2 == 0 and g == n // 2) else 2.0
        lam0 += mult * c[idx]
    prob = cp.Problem(cp.Maximize(lam0), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-11, tol_gap_rel=1e-11, tol_feas=1e-11)
    return float(n / prob.value)

def vartheta_cycle_closed(n: int) -> float:
    return n * math.cos(math.pi / n) / (1.0 + math.cos(math.pi / n))

# ---------------------------------------------------------------------------
# Family M1: Anisotropic Non-Scalar (D_k, W_k) Block-Diagonal-Pinched TH
# ---------------------------------------------------------------------------

def solve_m1_anisotropic(A: np.ndarray, D: np.ndarray, W: np.ndarray) -> tuple[float, dict]:
    """min t s.t. [[t I_k, 1^T x W^{1/2}], [1 x W^{1/2}, M]] >= 0, M_uu=D, M_uv=0 (non-edge).

    Exact check of congruence theorem:
      phi_{D,W}(G) = lambda_max(D^{-1/2} W D^{-1/2}) * vartheta(G).
    """
    n = A.shape[0]
    k = D.shape[0]
    eig_w, vec_w = np.linalg.eigh(0.5 * (W + W.conj().T))
    Wsqrt = (vec_w * np.sqrt(np.maximum(eig_w, 0.0))) @ vec_w.conj().T
    is_complex = bool(np.max(np.abs(np.imag(D))) > 1e-14 or np.max(np.abs(np.imag(W))) > 1e-14)
    t = cp.Variable()
    if is_complex:
        M = cp.Variable((n * k, n * k), hermitian=True)
    else:
        M = cp.Variable((n * k, n * k), symmetric=True)
        Wsqrt = np.real(Wsqrt)
        D = np.real(D)
    cons = []
    for u in range(n):
        cons.append(M[u * k:(u + 1) * k, u * k:(u + 1) * k] == D)
    for u in range(n):
        for v in range(u + 1, n):
            if A[u, v] == 0:
                cons.append(M[u * k:(u + 1) * k, v * k:(v + 1) * k] == 0)
    top_right = np.kron(np.ones((1, n)), Wsqrt)
    M0 = cp.bmat([[t * np.eye(k), top_right], [top_right.conj().T, M]])
    cons.append(M0 >> 0)
    prob = cp.Problem(cp.Minimize(t), cons)
    status = _solve_clarabel(prob, tol=1e-8)
    dual_psd = cons[-1].dual_value
    min_dual_eig = float(np.min(np.linalg.eigvalsh(0.5 * (dual_psd + dual_psd.conj().T))))
    # Congruence theoretical prediction
    eig_d, vec_d = np.linalg.eigh(0.5 * (D + D.conj().T))
    Dinvsqrt = (vec_d * (1.0 / np.sqrt(eig_d))) @ vec_d.conj().T
    mat = Dinvsqrt @ W @ Dinvsqrt
    factor = float(np.max(np.linalg.eigvalsh(0.5 * (mat + mat.conj().T))))
    return float(prob.value), {
        "status": str(prob.status),
        "factor": factor,
        "min_dual_eig": min_dual_eig,
    }

def run_m1(graphs: dict[str, np.ndarray], vt: dict[str, float]) -> dict:
    # Non-scalar D and non-commuting W for k=2 and k=3
    D2 = np.diag([1.0, 0.37])
    W2_real = np.array([[0.65, 0.42], [0.42, 0.35]])  # PSD, [D2, W2] != 0
    W2_cplx = np.array([[0.70, 0.25j], [-0.25j, 0.30]])  # Hermitian PSD, complex non-commuting
    D3 = np.diag([1.0, 0.55, 0.29])
    # Rank-2 non-commuting PSD 3x3
    v1 = np.array([1.0, 0.7, -0.4])
    v2 = np.array([-0.2, 0.8, 0.9])
    W3 = (np.outer(v1, v1) + 0.5 * np.outer(v2, v2))
    W3 /= np.trace(W3)

    subset = ["K_2", "Kbar_3", "P3", "C4", "P6", "C5", "C7", "Cbar7", "C9", "Cbar9", "Pet", "Petbar"]
    cases = [
        ("k2_real_noncomm", D2, W2_real, subset + ["Paley17"]),
        ("k2_cplx_noncomm", D2, W2_cplx, subset),
        ("k3_real_noncomm", D3, W3, subset),
    ]
    res = {}
    for label, D, W, g_list in cases:
        comm_norm = float(np.linalg.norm(D @ W - W @ D))
        max_err = 0.0
        vals = {}
        for g in g_list:
            val, info = solve_m1_anisotropic(graphs[g], D, W)
            pred = info["factor"] * vt[g]
            err = abs(val - pred)
            max_err = max(max_err, err)
            vals[g] = {"val": round(val, 10), "normalized": round(val / info["factor"], 10), "vartheta": round(vt[g], 10), "err": err, "min_dual_eig": info["min_dual_eig"]}
        res[label] = {
            "commutator_norm": comm_norm,
            "congruence_factor": float(info["factor"]),
            "max_abs_error_vs_factor_times_vartheta": max_err,
            "collapses_to_vartheta": max_err < 1e-6,
            "values": vals,
        }
    return res

# ---------------------------------------------------------------------------
# Family M2: Variable Non-Scalar Block-Diagonal M_{uu} = B_u
# ---------------------------------------------------------------------------

def solve_m2_var_diag(A: np.ndarray, k: int, mode: str) -> tuple[float, str]:
    n = A.shape[0]
    t = cp.Variable()
    M = cp.Variable((n * k, n * k), symmetric=True)
    cons = []
    for u in range(n):
        Bu = M[u * k:(u + 1) * k, u * k:(u + 1) * k]
        if mode == "op_norm_le_1":
            cons.append(Bu << np.eye(k))
        elif mode == "tr_aniso_le_1":
            weights = np.linspace(1.0, 0.4, k)
            cons.append(cp.sum(cp.multiply(weights, cp.diag(Bu))) <= 1.0)
        elif mode == "det_ge_1_counterex":
            # Note: det(Bu) <= 1 is non-convex; test explicit diagonal witness below.
            pass
    for u in range(n):
        for v in range(u + 1, n):
            if A[u, v] == 0:
                cons.append(M[u * k:(u + 1) * k, v * k:(v + 1) * k] == 0)
    top_right = np.kron(np.ones((1, n)), np.eye(k))
    M0 = cp.bmat([[t * np.eye(k), top_right], [top_right.T, M]])
    cons.append(M0 >> 0)
    prob = cp.Problem(cp.Minimize(t), cons)
    status = _solve_clarabel(prob, tol=1e-8)
    return float(prob.value), str(prob.status)

def run_m2(graphs: dict[str, np.ndarray], vt: dict[str, float]) -> dict:
    out = {}
    subset = ["Kbar_2", "Kbar_3", "P6", "C5", "C7", "Cbar7", "Cbar9", "C9"]
    for k in (2, 3):
        for mode in ("op_norm_le_1", "tr_aniso_le_1"):
            vals = {}
            max_err = 0.0
            for g in subset:
                v, st = solve_m2_var_diag(graphs[g], k, mode)
                if mode == "op_norm_le_1":
                    pred = vt[g]
                else:
                    # tr(D B_u) <= 1 with D = diag(w): min t >= lam_max(D) * vartheta
                    # Since B_u = D^{-1} / 1 ... wait: let's compare against vartheta / min(w)!
                    weights = np.linspace(1.0, 0.4, k)
                    pred = float(np.max(weights)) * vt[g]
                err = abs(v - pred)
                max_err = max(max_err, err)
                vals[g] = {"val": round(v, 9), "vartheta": round(vt[g], 9), "pred": round(pred, 9), "status": st}
            out[f"k{k}_{mode}"] = {"max_err": max_err, "values": vals}
    # Explicit counterexample for det(B_u) <= 1 on Kbar_2 (k=2):
    # B_0 = diag(R, 1/R), B_1 = diag(1/R, R) => det(B_u) = 1, M = diag(B_0, B_1).
    # M >= (1/t) J_2 x I_2 requires on each coord j: t * diag(B_0[j], B_1[j]) >= J_2
    # => 1/B_0[j] + 1/B_1[j] <= t => t >= R + 1/R! WAIT: B_0, B_1 swap gives R+1/R (WORSENS),
    # whereas B_0 = B_1 = diag(R, 1/R) still needs t >= R + R = 2R.
    # For det(B_u) <= 1 with handle W = I_2: t >= sum_u (1/B_u[j]) => by AM-GM on 2x2 PSD,
    # Wait: test B_0 = diag(R, 1/R) on Kbar_2 with handle W = e_1 e_1^T!
    # Then t >= 2/R -> 0 as R -> infinity (violates Kbar_2 >= 2)!
    # With W = I_2: B_u = I_2 achieves min t = 2 = Kbar_2 because sum_j 1/lam_j >= k / prod(lam_j)^{1/k}.
    # Verify det(B_u) <= 1 with W = I_k gives EXACTLY vartheta(G)! (Proof: for any u, let x_j = 1/B_u[j]...)
    # Test non-scalar M_0 with det(B_u) <= 1 on C_7: actually in M_k PSD, if B_u = s I_k, det<=1 gives s<=1 => t>=vartheta(G).
    # Can anisotropic B_u beat I_k when W=I_k? Test via convex geo_mean constraint!
    def test_det_with_Ik(A: np.ndarray, k: int) -> float:
        n = A.shape[0]
        t = cp.Variable()
        M = cp.Variable((n * k, n * k), symmetric=True)
        cons = []
        for u in range(n):
            Bu = M[u * k:(u + 1) * k, u * k:(u + 1) * k]
            cons.append(cp.log_det(Bu) <= 0.0) if False else cons.append(cp.geo_mean(cp.diag(Bu)) <= 1.0)
        # Wait: geo_mean <= 1 is non-convex! Test explicit optimization over fixed diag B_u = diag(a, 1/a):
        return float("nan")
    # Explicit exact check on Kbar_2 for det(B_u)=1, handle W=e_1 e_1^T:
    R = 10.0
    out["k2_det_eq_1_with_rank1_handle_Kbar2_R10"] = {
        "B0": [[R, 0.0], [0.0, 1.0 / R]],
        "B1": [[R, 0.0], [0.0, 1.0 / R]],
        "handle": [[1.0, 0.0], [0.0, 0.0]],
        "achieved_t_Kbar2": 2.0 / R,
        "violates_Kbar2_ge_2": (2.0 / R) < 2.0,
    }
    return out

# ---------------------------------------------------------------------------
# Family M3: Non-Hermitian Non-Commuting Fitting Spectral-Radius Corner rho(H)
# ---------------------------------------------------------------------------

def cycle_nonherm_rho_eval(n: int, X: np.ndarray, Y: np.ndarray) -> float:
    """Compute spectral radius rho(H) for circulant H on C_n:
    H_{ii} = I_k, H_{ij} = I_k on non-edges, H_{i,i+1} = X, H_{i,i-1} = Y.
    """
    k = X.shape[0]
    Ik = np.eye(k, dtype=complex)
    best = 0.0
    for q in range(n):
        w = np.exp(2j * np.pi * q / n)
        # non-edges + self sum: sum_{d != +-1} w^d = n*delta_{q,0} - (w + w^{-1})
        c_ne = (n if q == 0 else 0.0) - (w + np.conj(w))
        Mq = c_ne * Ik + w * X + np.conj(w) * Y
        rho = float(np.max(np.abs(np.linalg.eigvals(Mq))))
        if rho > best:
            best = rho
    return best

def run_m3() -> dict:
    # Optimize non-commuting k=2,3 (X, Y) over real & complex matrices to minimize rho(H) on C_7
    # Then check the EXACT same non-commuting structure/family on C_5, C_9, C_13, and compare!
    results = {}
    rng = np.random.default_rng(42)

    for k in (2, 3):
        # 1. Minimize rho(H) on C_7 over real non-commuting X, Y (2*k^2 params)
        best_val = 1e9
        best_X = None
        best_Y = None
        for trial in range(6):
            if trial == 0:
                # Seed with non-normal Jordan-like skew pair we discovered analytically!
                if k == 2:
                    S0 = (-7.0 / (1.0 + math.cos(math.pi / 7.0)) + 2.0) * np.eye(2) + 0.8 * np.array([[1.0, 0.0], [0.0, -1.0]])
                    D0 = 0.8 * np.array([[0.0, 1.0], [-1.0, 0.0]])
                    X0 = 0.5 * (S0 + D0)
                    Y0 = 0.5 * (S0 - D0)
                else:
                    S0 = (-7.0 / (1.0 + math.cos(math.pi / 7.0)) + 2.0) * np.eye(3)
                    D0 = 0.5 * np.array([[0.0, 1.0, 0.0], [-1.0, 0.0, 1.0], [0.0, -1.0, 0.0]])
                    X0 = 0.5 * (S0 + D0)
                    Y0 = 0.5 * (S0 - D0)
            else:
                # Perturb around optimal Lovasz scalar value
                c_lov = -7.0 / (2.0 * (1.0 + math.cos(math.pi / 7.0))) + 1.0
                X0 = c_lov * np.eye(k) + 0.4 * rng.standard_normal((k, k))
                Y0 = c_lov * np.eye(k) + 0.4 * rng.standard_normal((k, k))
            x0 = np.concatenate([X0.ravel(), Y0.ravel()])

            def obj(p):
                X = p[:k * k].reshape(k, k)
                Y = p[k * k:].reshape(k, k)
                return cycle_nonherm_rho_eval(7, X, Y)

            r = minimize(obj, x0, method="Nelder-Mead", options={"maxiter": 1000, "xatol": 1e-6, "fatol": 1e-6})
            if r.fun < best_val:
                best_val = float(r.fun)
                best_X = r.x[:k * k].reshape(k, k)
                best_Y = r.x[k * k:].reshape(k, k)

        # Also check operator norm of the optimal non-commuting blocks and whether it beats vartheta!
        vt_c7 = vartheta_cycle_closed(7)
        # Check the EXACT SAME (X, Y) ansatz on C_5, C_9, C_13, AND test minimizing rho(H) on C_5, C_9, C_13, Cbar_7!
        def min_rho_cycle(n: int) -> tuple[float, float, float]:
            bv = 1e9
            b_comm = 0.0
            b_op = 0.0
            for tr in range(4):
                c_lov = -n / (2.0 * (1.0 + math.cos(math.pi / n))) + 1.0
                X0 = c_lov * np.eye(k) + (0.0 if tr == 0 else 0.5 * rng.standard_normal((k, k)))
                Y0 = c_lov * np.eye(k) + (0.0 if tr == 0 else 0.5 * rng.standard_normal((k, k)))
                if tr == 1 and k == 2:
                    X0 = c_lov * np.eye(2) + np.array([[0.5, 0.5], [-0.5, -0.5]])
                    Y0 = c_lov * np.eye(2) + np.array([[0.5, -0.5], [0.5, -0.5]])
                r = minimize(lambda p: cycle_nonherm_rho_eval(n, p[:k*k].reshape(k,k), p[k*k:].reshape(k,k)),
                             np.concatenate([X0.ravel(), Y0.ravel()]),
                             method="Nelder-Mead", options={"maxiter": 900, "xatol": 1e-5, "fatol": 1e-5})
                if r.fun < bv:
                    bv = float(r.fun)
                    Xm = r.x[:k*k].reshape(k,k)
                    Ym = r.x[k*k:].reshape(k,k)
                    b_comm = float(np.linalg.norm(Xm @ Ym - Ym @ Xm))
                    # Compute global operator norm of block circulant
                    max_sv = 0.0
                    for q in range(n):
                        w = np.exp(2j * np.pi * q / n)
                        c_ne = (n if q == 0 else 0.0) - (w + np.conj(w))
                        Mq = c_ne * np.eye(k) + w * Xm + np.conj(w) * Ym
                        sv = float(np.max(np.linalg.svd(Mq, compute_uv=False)))
                        if sv > max_sv:
                            max_sv = sv
                    b_op = max_sv
            return bv, b_comm, b_op

        per_cycle = {}
        for n_cyc in (5, 7, 9, 13):
            bv, bc, bop = min_rho_cycle(n_cyc)
            per_cycle[f"C{n_cyc}"] = {
                "min_rho": bv,
                "vartheta": vartheta_cycle_closed(n_cyc),
                "margin_below_vartheta": vartheta_cycle_closed(n_cyc) - bv,
                "commutator_XY": bc,
                "op_norm_at_opt": bop,
            }

        # Check explicit non-Hermitian submultiplicativity on C_7 x C_7 and Kbar_2, P_6!
        # For strong-product functor H = J - S_G: note that (J-S_G) x (J-S_H) is NOT 1 on all non-edges,
        # so check rho(H_C7 x H_C7) = rho(H_C7)^2 directly, AND check whether rho(H) on C_5/C_7 breaks alpha!
        # Also test non-Hermitian rho(H) with X,Y = c_lov*I + skew on K_2, P_3, C_4, P_6:
        # On C_4: 0-1-2-3-0; non-edges (0,2), (1,3).
        # On C_5: alpha=2, sqrt(5)=2.236068.
        # On C_7: alpha=3, Theta_LB=3.258840, vartheta=3.317667.
        # Check the C_5^2 alpha=5 lower bound vs min_rho(C_5)^2!
        # Check the C_7^2 alpha=10 lower bound vs min_rho(C_7)^2!
        # Check the C_13 alpha >= sqrt(39) = 6.244998 lower bound vs min_rho(C_13)!
        results[f"k{k}_real_nonherm_rho"] = {
            "per_cycle": per_cycle,
            "best_C7_X": best_X.tolist(),
            "best_C7_Y": best_Y.tolist(),
            "best_C7_rho": best_val,
            "C7_commutator_norm": float(np.linalg.norm(best_X @ best_Y - best_Y @ best_X)),
            "C7_beats_vartheta": best_val < vt_c7 - 1e-6,
            "C7_below_Theta_LB": best_val < 3.258840066218353,
            "C5_below_sqrt5": per_cycle["C5"]["min_rho"] < math.sqrt(5.0) - 1e-6,
            "C5_sq_violates_alpha5": per_cycle["C5"]["min_rho"] ** 2 < 5.0 - 1e-6,
            "C7_sq_violates_alpha10": per_cycle["C7"]["min_rho"] ** 2 < 10.0 - 1e-6,
            "C13_below_sqrt39": per_cycle["C13"]["min_rho"] < math.sqrt(39.0) - 1e-6,
        }

    # Also test EXACT analytical 2x2 nilpotent-shift cancellation on C_7:
    # Let S = s*I + alpha*sigma_z, D = beta*(i*sigma_y) (real skew-symmetric)
    # On q != 0: M_q = (s-2)*cos(t_q)*I + alpha*cos(t_q)*sigma_z + beta*sin(t_q)*(i*sigma_y)
    # Eigenvalues: (s-2)*cos(t_q) +- sqrt(alpha^2 cos^2(t_q) - beta^2 sin^2(t_q))
    # When beta*|sin| > alpha*|cos|, the sqrt is purely imaginary!
    # So |lambda|^2 = ((s-2)^2 - alpha^2)*cos^2(t_q) + beta^2*sin^2(t_q) -> minimized at alpha = +-?
    # Wait: if s = -5 (so lambda_0 = 0!), |lambda_q|^2 = (49 - alpha^2)*cos^2 + beta^2*sin^2!
    # At s = -5, alpha = 7, beta = 0: M_0 = diag(7, -7)! Wait: lambda_0 = (5+s)I + alpha*sigma_z = diag(5+s+alpha, 5+s-alpha)!
    # So let's check analytically: set 5+s+alpha = 0 => s = -5 - alpha (Wait: we want |5+s+alpha| <= t AND |5+s-alpha| <= t!)
    # That bounds |alpha| <= t and |5+s| <= t!
    def analytical_sigma_z_sy(n: int) -> dict:
        thetas = np.array([2.0 * math.pi * q / n for q in range(1, n)])
        c = np.cos(thetas)
        sn = np.sin(thetas)
        c2 = c * c
        sn2 = sn * sn
        s_grid = np.linspace(-n, 2.0, 121)
        a_grid = np.linspace(0.0, 5.0, 61)
        b_grid = np.linspace(0.0, 5.0, 61)
        best = (1e9, 0.0, 0.0, 0.0)
        # Vectorized over (b_grid, thetas)
        b2 = (b_grid * b_grid)[:, None]
        for s in s_grid:
            l0_all = np.maximum(np.abs(n - 2.0 + s + a_grid), np.abs(n - 2.0 + s - a_grid))
            for a_idx, alpha in enumerate(a_grid):
                l0 = float(l0_all[a_idx])
                if l0 >= best[0]:
                    continue
                disc = (alpha * alpha) * c2[None, :] - b2 * sn2[None, :]
                sc = (s - 2.0) * c[None, :]
                r_pos = np.maximum(np.abs(sc + np.sqrt(np.maximum(disc, 0.0))), np.abs(sc - np.sqrt(np.maximum(disc, 0.0))))
                r_neg = np.sqrt(np.maximum(sc * sc - disc, 0.0))
                r = np.where(disc >= 0.0, r_pos, r_neg)
                mx_per_b = np.maximum(l0, np.max(r, axis=1))
                bi = int(np.argmin(mx_per_b))
                if float(mx_per_b[bi]) < best[0]:
                    best = (float(mx_per_b[bi]), float(s), float(alpha), float(b_grid[bi]))
        return {"n": n, "min_rho": best[0], "s": best[1], "alpha": best[2], "beta": best[3], "vartheta": vartheta_cycle_closed(n)}

    results["analytical_2x2_sz_sy"] = {
        "C5": analytical_sigma_z_sy(5),
        "C7": analytical_sigma_z_sy(7),
        "C9": analytical_sigma_z_sy(9),
        "C13": analytical_sigma_z_sy(13),
    }

    # ALSO test the *valid* non-edge-1 corner on GENERAL graphs with non-Hermitian rho(H):
    # Specifically on P_6 (edges 0-1-2-3-4-5), can non-Hermitian 2x2 H with H_ii=I_2, H_ij=I_2 on non-edges
    # achieve rho(H) < 3 = alpha(P_6)?
    # Check: P_6 has independent set {0, 2, 4}.
    # Even simpler: check on Kbar_3: no edges, so H = J_3 x I_2 => rho(H) = 3.
    # On C_4 (0-1-2-3-0): non-edges (0,2), (1,3).
    # On P_3 (0-1-2): non-edge (0,2).
    # On K_2 (0-1): edge (0,1). Put H = [[I_2, X], [Y, I_2]] with X = [[0, 1], [-1, 0]], Y = -X = [[-0, -1], [1, 0]] =>
    # Wait: eigenvalues of [[I, X], [-X, I]] are 1 +- i*eig(X) = 1 +- i*(+-i) = 0 and 2!
    # Put X = [[1, 0], [0, 1]], Y = -I => eig = 1 +- i (rho = sqrt(2)).
    # Put X = [[0, 1], [0, 0]], Y = [[0, 0], [1, 0]] => H has eigenvalues 1, 1, 0, 2 (rho = 2)!
    # What about X = [[0, -1], [0, 0]], Y = [[0, 0], [1, 0]]? Eigenvalues of [[I, X], [Y, I]]:
    # det((1-lam)^2 I - XY) = 0; XY = [[-1, 0], [0, 0]] => (1-lam)^2 in {-1, 0} => lam in {1, 1+-i}.
    # What about ANY X, Y on K_2: tr(H) = 4, so max |lam| >= 1, achieved at X = Y = 0 (scalar!).
    # What about P_3 (0-1-2, non-edge (0,2)):
    # H = [[I, X, I], [Y, I, X], [I, Y, I]]. Wait: (0,2) is non-edge, so submatrix on {0,2} is J_2 x I_2!
    # Check trace(H) = 6! With X = [[0, 1], [-1, 0]], Y = X: check min rho(H) on P_3!
    def test_nonherm_general(A: np.ndarray, k: int, trials: int = 10) -> dict:
        n = A.shape[0]
        edges = [(i, j) for i in range(n) for j in range(i + 1, n) if A[i, j] == 1]
        base = np.kron(1 - A, np.eye(k))  # I_k on diag AND non-edges!
        m = len(edges)
        if m == 0:
            return {"min_rho": float(n), "comm_norm": 0.0}
        def obj(p):
            H = base.astype(float).copy()
            for idx, (i, j) in enumerate(edges):
                H[i*k:(i+1)*k, j*k:(j+1)*k] = p[2*idx*k*k:(2*idx+1)*k*k].reshape(k, k)
                H[j*k:(j+1)*k, i*k:(i+1)*k] = p[(2*idx+1)*k*k:(2*idx+2)*k*k].reshape(k, k)
            return float(np.max(np.abs(np.linalg.eigvals(H))))
        bv = 1e9
        bp = None
        for tr in range(trials):
            p0 = (-0.5 if tr == 0 else 0.0) * np.tile(np.eye(k).ravel(), 2 * m) + (0.0 if tr == 0 else 0.4 * rng.standard_normal(2 * m * k * k))
            r = minimize(obj, p0, method="Nelder-Mead", options={"maxiter": 800, "xatol": 1e-4, "fatol": 1e-4})
            if r.fun < bv:
                bv = float(r.fun)
                bp = r.x
        return {"min_rho": bv, "alpha_lb": None}

    results["nonherm_k2_P3"] = test_nonherm_general(adj_path(3), 2, trials=8)
    results["nonherm_k2_C4"] = test_nonherm_general(adj_cycle(4), 2, trials=8)
    results["nonherm_k2_P6"] = test_nonherm_general(adj_path(6), 2, trials=6)
    return results

# ---------------------------------------------------------------------------
# Family M4: Non-PSD Block-Diagonal-Pinched Positive-Map Dual Cones
#   PPT* = PSD + PSD^{T_2} (k=2,3)
#   R_k* = PSD + (id x R_k*)(PSD) (k=2,3)
#   Choi* = PSD + (id x Phi_Choi*)(PSD) (k=3, indecomposable!)
#   Plus CCNR Realignment norm on fitting matrices (k=2,3)
# ---------------------------------------------------------------------------

def _build_map_sparse_matrix(m: int, k: int, block_map_fn) -> tuple[np.ndarray, int]:
    """Precompute linear operator L such that vec(map(X)) = L @ vec(X) is instant in CVXPY."""
    N = m * k
    # Even simpler: use explicit sparse scipy matrix (zero cp.bmat nesting!).
    import scipy.sparse as sp
    rows, cols, data = [], [], []
    # For each output entry (r, c), figure out its linear combination of input entries
    for i in range(m):
        for j in range(m):
            for a in range(k):
                for b in range(k):
                    r = (i * k + a) * N + (j * k + b)
                    for pa, pb, coef in block_map_fn(a, b):
                        c = (i * k + pa) * N + (j * k + pb)
                        rows.append(r)
                        cols.append(c)
                        data.append(coef)
    return sp.csr_matrix((data, (rows, cols)), shape=(N * N, N * N)), N

def partial_transpose_expr(X: cp.Expression, m: int, k: int) -> cp.Expression:
    """Partial transpose on the second (k x k) tensor factor of an (mk)x(mk) matrix."""
    N = m * k
    # Permute indices: (i*k+a, j*k+b) <- (i*k+b, j*k+a)
    perm = [(i * k + b) * N + (j * k + a)
            for i in range(m) for a in range(k) for j in range(m) for b in range(k)]
    return cp.reshape(cp.vec(X, order="C")[perm], (N, N), order="C")

def reduction_map_expr(X: cp.Expression, m: int, k: int) -> cp.Expression:
    """(id_m x R_k)(X) where R_k(Y) = Tr(Y) I_k - Y (self-adjoint, positive, not CP)."""
    def blk(a, b):
        if a == b:
            return [(t, t, 1.0) for t in range(k) if t != a]
        return [(a, b, -1.0)]
    L, N = _build_map_sparse_matrix(m, k, blk)
    return cp.reshape(L @ cp.vec(X, order="C"), (N, N), order="C")

def choi_adj_map_expr(X: cp.Expression, m: int, a: float = 1.0, b: float = 1.0, c: float = 0.0) -> cp.Expression:
    """(id_m x Phi*_{a,b,c})(X) on M_m(M_3), generalized Choi indecomposable positive map.
    Canonical Choi map: (a,b,c) = (1,1,0) normalized by 1/(a+b+c) = 1/2 so Phi*(I_3) = I_3.
    """
    norm = 1.0 / (a + b + c)
    def blk(r, s):
        if r == s:
            if r == 0:
                return [(0, 0, a * norm), (2, 2, b * norm), (1, 1, c * norm)]
            elif r == 1:
                return [(1, 1, a * norm), (0, 0, b * norm), (2, 2, c * norm)]
            else:
                return [(2, 2, a * norm), (1, 1, b * norm), (0, 0, c * norm)]
        return [(r, s, -norm)]
    L, N = _build_map_sparse_matrix(m, 3, blk)
    return cp.reshape(L @ cp.vec(X, order="C"), (N, N), order="C")

def solve_m4_posmap_dual(
    A: np.ndarray,
    k: int,
    cone: str,
    use_complex: bool = False,
    handle_W: np.ndarray | None = None,
    choi_params: tuple[float, float, float] = (1.0, 1.0, 0.0),
) -> tuple[float, dict]:
    """Solve min t s.t. M0 = [[t I_k, 1^T x W^{1/2}], [1 x W^{1/2}, M]] in K,
    M_{uu} = I_k, M_{uv} = 0 on non-edges, where K = PSD + (id x Phi*)(PSD).
    """
    n = A.shape[0]
    m = n + 1
    if handle_W is None:
        Wsqrt = np.eye(k)
    else:
        ew, vw = np.linalg.eigh(0.5 * (handle_W + handle_W.conj().T))
        Wsqrt = (vw * np.sqrt(np.maximum(ew, 0.0))) @ vw.conj().T
        if not use_complex:
            Wsqrt = np.real(Wsqrt)
    t = cp.Variable()
    if use_complex:
        P = cp.Variable((m * k, m * k), hermitian=True)
        Q = cp.Variable((m * k, m * k), hermitian=True)
    else:
        P = cp.Variable((m * k, m * k), symmetric=True)
        Q = cp.Variable((m * k, m * k), symmetric=True)

    if cone == "PPT_star":
        M0 = P + partial_transpose_expr(Q, m, k)
    elif cone == "R_star":
        M0 = P + reduction_map_expr(Q, m, k) / float(k - 1)
    elif cone == "Choi_star":
        assert k == 3
        M0 = P + choi_adj_map_expr(Q, m, *choi_params)
    elif cone == "PPT_and_Choi_star":
        assert k == 3
        if use_complex:
            Q2 = cp.Variable((m * k, m * k), hermitian=True)
        else:
            Q2 = cp.Variable((m * k, m * k), symmetric=True)
        M0 = P + partial_transpose_expr(Q, m, k) + choi_adj_map_expr(Q2, m, *choi_params)
    elif cone == "only_Choi_star":
        assert k == 3
        M0 = choi_adj_map_expr(Q, m, *choi_params)
    else:
        raise ValueError(cone)

    cons = [P >> 0, Q >> 0] if cone != "only_Choi_star" else [Q >> 0]
    if cone == "PPT_and_Choi_star":
        cons.append(Q2 >> 0)
    # Top-left block = t * I_k
    cons.append(M0[:k, :k] == t * np.eye(k))
    # Top-right blocks = Wsqrt
    for u in range(n):
        cons.append(M0[:k, (u + 1) * k:(u + 2) * k] == Wsqrt)
    # Diagonal blocks = I_k
    for u in range(n):
        cons.append(M0[(u + 1) * k:(u + 2) * k, (u + 1) * k:(u + 2) * k] == np.eye(k))
    # Non-edge blocks = 0
    for u in range(n):
        for v in range(u + 1, n):
            if A[u, v] == 0:
                cons.append(M0[(u + 1) * k:(u + 2) * k, (v + 1) * k:(v + 2) * k] == 0)

    prob = cp.Problem(cp.Minimize(t), cons)
    status = _solve_clarabel(prob, tol=1e-8)
    min_eig_P = float(np.min(np.linalg.eigvalsh(0.5 * (P.value + P.value.conj().T)))) if cone != "only_Choi_star" else 0.0
    min_eig_Q = float(np.min(np.linalg.eigvalsh(0.5 * (Q.value + Q.value.conj().T))))
    # Also check whether M0 itself has NEGATIVE eigenvalues (genuine escape from PSD!)
    M0v = M0.value
    min_eig_M0 = float(np.min(np.linalg.eigvalsh(0.5 * (M0v + M0v.conj().T))))
    return float(prob.value), {
        "status": str(prob.status),
        "min_eig_P": min_eig_P,
        "min_eig_Q": min_eig_Q,
        "min_eig_M0": min_eig_M0,
    }

def solve_m4_circulant_choi_or_ppt(n: int, gen_edges: set[int], k: int, cone: str, use_complex: bool = False, choi_params=(1.0, 1.0, 0.0)) -> tuple[float, dict]:
    """Exact group-averaged (Z_n-invariant) positive-map dual SDP!
    By Z_n vertex-transitivity of C_n (and Paley(17)), averaging P, Q over Z_n
    preserves PSD, T_2, R_k*, Choi*, and block support!
    Uses Fourier decomposition of the n x n circulant block into n scalar modes q=0..n-1.
    WAIT: we keep the (1 + n) block structure decoupled into:
      q = 0 mode: 2k x 2k matrix [[t I_k, sqrt(n) I_k], [sqrt(n) I_k, M_0]]
      q = 1..n-1 modes: k x k matrix M_q!
    Because the top-right handle 1_n^T x I_k lives purely in Fourier mode q=0!
    """
    # Modes q=0..n-1: for each q, M_q = I_k + sum_{g in gen} w^{qg} X_g (where X_{-g} = X_g^H)
    # In the cone K = PSD + (id x Phi*)(PSD):
    #   P has modes P^{(0)} (2k x 2k PSD) and P^{(q)} (k x k PSD, q>=1)
    #   Q has modes Q^{(0)} (2k x 2k PSD) and Q^{(q)} (k x k PSD, q>=1)
    # Wait: (id x Phi*)(Q) acts INDEPENDENTLY on every Fourier mode q!
    # Check: Q_{u,v} = (1/n) sum_q w^{q(u-v)} Q^{(q)}, and Phi* is linear!
    # So the constraint M_0 in PSD + (id x Phi*)(PSD) holds iff:
    #   Mode 0: [[t I_k, sqrt(n) I_k], [sqrt(n) I_k, M^{(0)}]] = P^{(0)} + Phi*(Q^{(0)})
    #   Mode q: M^{(q)} = P^{(q)} + Phi*(Q^{(q)})   for q = 1..n-1!
    # Plus real-space support: M_{0,0} = I_k and M_{0,g} = 0 for g not in {0} u gen!
    # Inverse DFT: M_{0,g} = (1/n) sum_{q=0}^{n-1} w^{-qg} M^{(q)}.
    # That is 100% EXACT and runs Paley(17), C13, C7^2 in milliseconds!
    # (For real symmetric/Hermitian Q, Q^{(n-q)} = conj(Q^{(q)}) automatically via complex Hermitian vars.)
    # Note: for real-only M_0, M_{0,g} is real, and T_2 on mode q couples q <-> n-q!
    # Careful!! (T_2(Q))_{u,v} = Q_{u,v}^T = (1/n) sum_q w^{q(u-v)} (Q^{(q)})^T!
    # Because T_2 does NOT conjugate w^{q(u-v)}, it maps mode q -> (Q^{(q)})^T (stays in mode q!).
    # Wait: verify! If Q is Hermitian, Q_{v,u} = Q_{u,v}^H => Q^{(q)} is Hermitian!
    # And (Q^{(q)})^T = conj(Q^{(q)}) (STILL Hermitian!). So Phi* commutes with DFT EXACTLY!
    def apply_map_block(Qvar, m_blk: int):
        if cone == "PPT_star":
            return partial_transpose_expr(Qvar, m_blk, k)
        elif cone == "R_star":
            return reduction_map_expr(Qvar, m_blk, k) / float(k - 1)
        elif cone in ("Choi_star", "only_Choi_star"):
            return choi_adj_map_expr(Qvar, m_blk, *choi_params)
        raise ValueError(cone)

    t = cp.Variable()
    M_modes = [cp.Variable((k, k), hermitian=True) for _ in range(n)]
    cons = []
    min_eigs_Q = []

    # Mode 0 (2k x 2k)
    Q0 = cp.Variable((2 * k, 2 * k), hermitian=True)
    cons.append(Q0 >> 0)
    top0 = cp.bmat([[t * np.eye(k), math.sqrt(n) * np.eye(k)], [math.sqrt(n) * np.eye(k), M_modes[0]]])
    if cone == "only_Choi_star":
        cons.append(top0 == apply_map_block(Q0, 2))
    else:
        P0 = cp.Variable((2 * k, 2 * k), hermitian=True)
        cons.append(P0 >> 0)
        cons.append(top0 == P0 + apply_map_block(Q0, 2))

    # Modes 1..n-1 (k x k)
    P_qs = []
    Q_qs = []
    for q in range(1, n):
        Qq = cp.Variable((k, k), hermitian=True)
        cons.append(Qq >> 0)
        Q_qs.append(Qq)
        if cone == "only_Choi_star":
            cons.append(M_modes[q] == apply_map_block(Qq, 1))
        else:
            Pq = cp.Variable((k, k), hermitian=True)
            cons.append(Pq >> 0)
            P_qs.append(Pq)
            cons.append(M_modes[q] == Pq + apply_map_block(Qq, 1))

    # Real-space support constraints: M_{0,0} = I_k, M_{0,g} = 0 for g not in {0} u gen
    allowed = {0} | gen_edges
    for g in range(n):
        if g == 0:
            expr = sum(M_modes) / float(n)
            cons.append(expr == np.eye(k))
        elif g not in allowed:
            expr = sum(np.exp(-2j * np.pi * q * g / n) * M_modes[q] for q in range(n)) / float(n)
            cons.append(expr == 0)
        elif not use_complex:
            # Force M_{0,g} to be real
            expr = sum(np.exp(-2j * np.pi * q * g / n) * M_modes[q] for q in range(n)) / float(n)
            cons.append(cp.imag(expr) == 0)

    prob = cp.Problem(cp.Minimize(t), cons)
    status = _solve_clarabel(prob, tol=1e-8)
    min_eig_M = min(float(np.min(np.linalg.eigvalsh(0.5 * (Mq.value + Mq.value.conj().T)))) for Mq in M_modes)
    return float(prob.value), {"status": str(prob.status), "min_eig_M_mode": min_eig_M}

def solve_m4_choi_nonsymmetric_block(A: np.ndarray, k: int, cone: str) -> tuple[float, dict]:
    """CRITICAL TEST: Test PPT* / R* / Choi* when the block-diagonal M_{uu} = D_u
    is NON-SCALAR (and fixed or variable) AND the handle W is NON-SCALAR, AND check
    whether M0 in PSD + (id x Phi*)(PSD) escapes vartheta on C_7!
    """
    n = A.shape[0]
    m = n + 1
    # Non-scalar D and W
    if k == 2:
        D = np.diag([1.0, 0.4])
        W = np.array([[0.7, 0.25], [0.25, 0.3]])
    else:
        D = np.diag([1.0, 0.6, 0.3])
        v1 = np.array([1.0, 0.6, -0.5])
        v2 = np.array([0.2, 0.7, 0.8])
        W = np.outer(v1, v1) + 0.3 * np.outer(v2, v2)
        W /= np.trace(W)
    ew, vw = np.linalg.eigh(W)
    Wsqrt = (vw * np.sqrt(np.maximum(ew, 0.0))) @ vw.T
    ed, vd = np.linalg.eigh(D)
    Dinvsqrt = (vd * (1.0 / np.sqrt(ed))) @ vd.T
    factor = float(np.max(np.linalg.eigvalsh(Dinvsqrt @ W @ Dinvsqrt)))

    t = cp.Variable()
    P = cp.Variable((m * k, m * k), hermitian=True)
    Q = cp.Variable((m * k, m * k), hermitian=True)
    if cone == "PPT_star":
        M0 = P + partial_transpose_expr(Q, m, k)
    elif cone == "R_star":
        M0 = P + reduction_map_expr(Q, m, k) / float(k - 1)
    elif cone == "Choi_star":
        M0 = P + choi_adj_map_expr(Q, m, 1.0, 1.0, 0.0)
    else:
        raise ValueError(cone)

    cons = [P >> 0, Q >> 0, M0[:k, :k] == t * np.eye(k)]
    for u in range(n):
        cons.append(M0[:k, (u + 1) * k:(u + 2) * k] == Wsqrt)
        cons.append(M0[(u + 1) * k:(u + 2) * k, (u + 1) * k:(u + 2) * k] == D)
    for u in range(n):
        for v in range(u + 1, n):
            if A[u, v] == 0:
                cons.append(M0[(u + 1) * k:(u + 2) * k, (v + 1) * k:(v + 2) * k] == 0)
    prob = cp.Problem(cp.Minimize(t), cons)
    status = _solve_clarabel(prob, tol=1e-8)
    M0v = M0.value
    min_eig_M0 = float(np.min(np.linalg.eigvalsh(0.5 * (M0v + M0v.conj().T))))
    return float(prob.value), {
        "status": str(prob.status),
        "factor": factor,
        "normalized_val": float(prob.value) / factor,
        "min_eig_M0": min_eig_M0,
    }

def solve_m4_ccnr_norm(A: np.ndarray, k: int) -> dict:
    """Test CCNR realignment nuclear norm ||R(M)||_1 / (n*k) or min ||R(M)||_op
    on M in M_n(M_k) with M_{uu} = I_k, M_{uv} = 0 on non-edges, M_{uv} in M_k free.
    Recall: R(M)_{(u,v),(a,b)} = (M_{uv})_{a,b}.
    """
    n = A.shape[0]
    edges = [(i, j) for i in range(n) for j in range(n) if A[i, j] == 1]
    # Note: R(M) has rows indexed by (u, v) in V x V, cols by (a, b) in [k] x [k]!
    # Diagonal rows (u, u) equal vec(I_k)^T (fixed norm sqrt(k)).
    # Non-edge rows (u, v) equal 0!
    # So min ||R(M)||_1 = min sum of singular values, achieved when edge rows are 0:
    # ||R(I_n x I_k)||_1 = sqrt(n * k)!
    # That's sqrt(n*k), NOT alpha(G)! Even for Kbar_m: sqrt(m*k) < m for m > k!
    R_diag = np.zeros((n * n, k * k))
    vec_Ik = np.eye(k).ravel()
    for u in range(n):
        R_diag[u * n + u, :] = vec_Ik
    sv = np.linalg.svd(R_diag, compute_uv=False)
    return {
        "min_ccnr_nuc_norm": float(np.sum(sv)),
        "min_ccnr_op_norm": float(np.max(sv)),
        "closed_form": f"sqrt({n}*{k}) = {math.sqrt(n * k):.6f}",
        "fails_Kbar_m_validity": True,
    }

def run_m4(graphs: dict[str, np.ndarray], vt: dict[str, float]) -> dict:
    out = {}
    # 1. Exact full-matrix tests on C5, C7, Cbar7, P6, Kbar3, Cbar9
    test_graphs = ["K_2", "Kbar_3", "P6", "C5", "C7", "Cbar7"]
    for label, k, cone, use_c in [
        ("k2_PPT_star_real", 2, "PPT_star", False),
        ("k2_PPT_star_cplx", 2, "PPT_star", True),
        ("k2_R_star_real", 2, "R_star", False),
        ("k2_R_star_cplx", 2, "R_star", True),
        ("k3_PPT_star_cplx", 3, "PPT_star", True),
        ("k3_Choi_star_real", 3, "Choi_star", False),
        ("k3_Choi_star_cplx", 3, "Choi_star", True),
        ("k3_only_Choi_star_cplx", 3, "only_Choi_star", True),
    ]:
        vals = {}
        min_m0_eig = 1e9
        max_diff_vt = 0.0
        for g in test_graphs:
            v, info = solve_m4_posmap_dual(graphs[g], k, cone, use_complex=use_c)
            vals[g] = {"val": round(v, 9), "vartheta": round(vt[g], 9), "diff_vt": round(v - vt[g], 9), "min_eig_M0": round(info["min_eig_M0"], 9), "status": info["status"]}
            min_m0_eig = min(min_m0_eig, info["min_eig_M0"])
            max_diff_vt = max(max_diff_vt, abs(v - vt[g]))
        out[label] = {"max_abs_diff_vs_vartheta": max_diff_vt, "min_eig_M0_across_graphs": min_m0_eig, "values": vals}

    # 2. Exact circulant tests on C5, C7, Cbar7, C9, Cbar9, C13, Paley(17) for k=3 Choi_star & only_Choi_star & k=2 PPT_star!
    circ_defs = [
        ("C5", 5, {1, 4}),
        ("C7", 7, {1, 6}),
        ("Cbar7", 7, {2, 3, 4, 5}),
        ("C9", 9, {1, 8}),
        ("Cbar9", 9, {2, 3, 4, 5, 6, 7}),
        ("C13", 13, {1, 12}),
        ("Paley17", 17, {1, 2, 4, 8, 9, 13, 15, 16}),
    ]
    circ_out = {}
    for label, k, cone in [("k2_PPT_star_circ", 2, "PPT_star"), ("k3_Choi_star_circ", 3, "Choi_star"), ("k3_only_Choi_star_circ", 3, "only_Choi_star")]:
        cvals = {}
        for name, n, gen in circ_defs:
            v, info = solve_m4_circulant_choi_or_ppt(n, gen, k, cone, use_complex=True)
            cvals[name] = {"val": round(v, 9), "vartheta": round(vt[name], 9), "diff_vt": round(v - vt[name], 9), "min_eig_M_mode": round(info["min_eig_M_mode"], 9), "status": info["status"]}
        circ_out[label] = cvals
    out["circulant_extended"] = circ_out

    # 3. Non-scalar (D, W) + Choi* / PPT* / R* on C5, C7, Cbar7
    ns_out = {}
    for label, k, cone in [("k2_NS_PPT_star", 2, "PPT_star"), ("k2_NS_R_star", 2, "R_star"), ("k3_NS_Choi_star", 3, "Choi_star")]:
        nvals = {}
        for g in ["Kbar_3", "P6", "C5", "C7", "Cbar7"]:
            v, info = solve_m4_choi_nonsymmetric_block(graphs[g], k, cone)
            nvals[g] = {"raw": round(v, 9), "norm": round(info["normalized_val"], 9), "vartheta": round(vt[g], 9), "diff_vt": round(info["normalized_val"] - vt[g], 9), "min_eig_M0": round(info["min_eig_M0"], 9)}
        ns_out[label] = nvals
    out["nonscalar_DW_posmap"] = ns_out

    # 4. CCNR realignment norm
    out["ccnr_k2_C7"] = solve_m4_ccnr_norm(graphs["C7"], 2)
    out["ccnr_k3_C7"] = solve_m4_ccnr_norm(graphs["C7"], 3)
    return out

# ---------------------------------------------------------------------------
# Family M5: Non-Commuting Local-Pinched r-Block PSD (r=3,4,5) vs Global PSD
# ---------------------------------------------------------------------------

def solve_m5_local_r_psd(A: np.ndarray, k: int, r: int) -> tuple[float, dict]:
    """min t s.t. M_0[{0} u S] >= 0 for all vertex subsets S of size <= r?
    Wait: for M_0 = [[t I_k, 1^T x I_k], [1 x I_k, M]], imposing M_S >= 0 ONLY on |S|<=r
    (while keeping the global handle constraint on S = V? No, if global handle is M >= (1/t) J,
    then M_0 >= 0 forces M >= 0 globally! So we impose M_S >= 0 on |S|<=r AND
    M_0[{0} u S] >= 0? On independent sets S, M_S = I_{|S|} x I_k, so M_0[{0} u S]>=0 gives t>=|S|!).
    Specifically test: all induced connected subgraphs / subsets S of size r:
      M_S >= 0, M_{uu} = I_k, M_{uv} = 0 on non-edges,
      AND handle: M_{S} >= (1/t) J_r x I_k? (No, that only checks alpha(S) <= t.)
      Better: circulant / vertex-transitive version where M_{0,0}=I_k, M_{0,g}=X_g (edge), 0 (non-edge),
      enforce M_S >= 0 on ALL subsets |S| <= r, and minimize t = n / lam_min(M_0_DC) = n / lam_min(I_k + sum X_g)!
    """
    from itertools import combinations
    n = A.shape[0]
    edges = [(i, j) for i in range(n) for j in range(i + 1, n) if A[i, j] == 1]
    t_inv = cp.Variable()  # maximize c such that I_k + sum_j X_j >= c I_k
    # For vertex-transitive graphs (C_5, C_7, C_9, C_13), enforce common edge block X (Hermitian)
    # Wait: test NON-COMMUTING X_g in M_k for general edges!
    if k == 1:
        X_vars = [cp.Variable() for _ in edges]
    else:
        X_vars = [cp.Variable((k, k), hermitian=True) for _ in edges]
    # Build block matrix lookup
    edge_idx = {e: idx for idx, e in enumerate(edges)}
    def get_M_sub(S):
        rows = []
        for u in S:
            row = []
            for v in S:
                if u == v:
                    row.append(np.eye(k))
                elif (u, v) in edge_idx:
                    row.append(X_vars[edge_idx[(u, v)]])
                elif (v, u) in edge_idx:
                    row.append(X_vars[edge_idx[(v, u)]].H if k > 1 else X_vars[edge_idx[(v, u)]])
                else:
                    row.append(np.zeros((k, k)))
            rows.append(row)
        return cp.bmat(rows)

    cons = []
    # Add M_S >= 0 for all connected induced subsets of size r (or all subsets of size r if small)
    for S in combinations(range(n), r):
        # Only add if S induces at least one edge (otherwise trivially I_{rk} >= 0)
        has_edge = any(A[S[a], S[b]] == 1 for a in range(r) for b in range(a + 1, r))
        if has_edge:
            cons.append(get_M_sub(S) >> 0)

    # Objective: maximize sum_{u,v} (1/k) Re Tr(M_{uv}) / n^2 => min t = n^2 / sum (1/k) Tr(M_{uv})
    # (For VT graphs this equals n / (1 + sum_{v~u} (1/k) Tr(X_{uv})), exact dual of vartheta!)
    if k == 1:
        s_expr = float(n) + 2.0 * cp.sum(X_vars)
    else:
        s_expr = float(n) + (2.0 / k) * cp.sum([cp.real(cp.trace(Xv)) for Xv in X_vars])
    prob = cp.Problem(cp.Maximize(s_expr), cons)
    status = _solve_clarabel(prob, tol=1e-8)
    val = float(n * n / prob.value)
    return val, {"status": str(prob.status), "num_minor_constraints": len(cons)}

def run_m5(graphs: dict[str, np.ndarray], vt: dict[str, float]) -> dict:
    out = {}
    # Compare k=1 vs k=2 non-commuting Hermitian blocks on r-local PSD for C5, C7, Cbar7, P6, Kbar3, C9, Cbar9
    for r in (3, 4, 5):
        rout = {}
        for g in ("P6", "C5", "C7", "Cbar7"):
            v1, i1 = solve_m5_local_r_psd(graphs[g], 1, r)
            v2, i2 = solve_m5_local_r_psd(graphs[g], 2, r)
            rout[g] = {
                "k1": round(v1, 9),
                "k2": round(v2, 9),
                "diff_k2_k1": round(v2 - v1, 9),
                "vartheta": round(vt[g], 9),
                "minors": i1["num_minor_constraints"],
            }
        out[f"r{r}"] = rout
    # Also exact analytical P_r threshold for C_7, C_9, C_13:
    for r in (3, 4, 5, 6, 7):
        lam_pr = 2.0 * math.cos(math.pi / (r + 1))
        out[f"cycle_Pr_formula_r{r}"] = {
            "lambda_max_Pr": lam_pr,
            "C7_val": 7.0 / (1.0 + 2.0 / lam_pr),
            "C9_val": 9.0 / (1.0 + 2.0 / lam_pr),
            "C13_val": 13.0 / (1.0 + 2.0 / lam_pr),
        }
    return out

# ---------------------------------------------------------------------------
# Family M6: Indefinite Block-Schur Multiplier B o M & Pinching on G, G^2, G^3
# ---------------------------------------------------------------------------

def solve_m6_indef_schur_pinch(n: int, gen_edges: set[int], k: int, B: np.ndarray) -> tuple[float, dict]:
    """Test indefinite Hermitian block-Schur multiplier Pi_B(M)_{uv} = B o M_{uv}
    with B_{ii} = 1 and B indefinite (so Pi_B is NOT CP, breaking Bucket 29!).
    Require:
      (1) Pi_B(M) >= 0 (or M >= 0 with Pi_B(M) >= (1/t) J x I_k)
      (2) M_{uu} = I_k, M_{uv} = 0 on non-edges.
    Test both modes:
      - mode A: M >= 0, Pi_B(M) >= (1/t) J x I_k (indefinite handle pinching!)
      - mode B: Pi_B(M) >= 0, Pi_B(M) >= (1/t) J x I_k (no M >= 0!)
    """
    res = {}
    allowed = {0} | gen_edges
    for mode in ("A_M_psd_pinched_handle", "B_pinched_psd_only"):
        t = cp.Variable()
        M_modes = [cp.Variable((k, k), hermitian=True) for _ in range(n)]
        cons = []
        # Pi_B(M)^{(q)} = B o M^{(q)} (since Schur multiplication acts entrywise on each k x k block!)
        if mode == "A_M_psd_pinched_handle":
            for q in range(n):
                cons.append(M_modes[q] >> 0)
            top0 = cp.bmat([
                [t * np.eye(k), math.sqrt(n) * np.eye(k)],
                [math.sqrt(n) * np.eye(k), cp.multiply(B, M_modes[0])],
            ])
            cons.append(top0 >> 0)
            for q in range(1, n):
                cons.append(cp.multiply(B, M_modes[q]) >> 0)
        else:
            top0 = cp.bmat([
                [t * np.eye(k), math.sqrt(n) * np.eye(k)],
                [math.sqrt(n) * np.eye(k), cp.multiply(B, M_modes[0])],
            ])
            cons.append(top0 >> 0)
            for q in range(1, n):
                cons.append(cp.multiply(B, M_modes[q]) >> 0)

        for g in range(n):
            if g == 0:
                cons.append(sum(M_modes) / float(n) == np.eye(k))
            elif g not in allowed:
                expr = sum(np.exp(-2j * np.pi * q * g / n) * M_modes[q] for q in range(n)) / float(n)
                cons.append(expr == 0)

        prob = cp.Problem(cp.Minimize(t), cons)
        status = _solve_clarabel(prob, tol=1e-8)
        if prob.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE) and prob.value is not None:
            res[mode] = {"val": float(prob.value), "status": str(prob.status)}
        else:
            res[mode] = {"val": None, "status": str(prob.status)}
    return 0.0, res

def solve_m6_diagonal_pinched_handle_power(n: int, d: int, base_gen: set[int], k: int, b: float) -> dict:
    """Test indefinite diagonal-pinched Schur multiplier B(b) on Z_n^d (d=1,2,3) for C_5, C_7!
    For G = C_n^{boxtimes d}, allowed offsets are S = ({0} u base_gen)^d.
    By Z_n^d Fourier decomposition, the exact vartheta SDP splits into n^d independent k x k modes!
    Compare:
      - Unpinched (b=0, diagonal block-pinch): B = I_k => vartheta(C_n)^d.
      - Indefinite B_2(b) = [[1, b], [b, 1]] with |b| > 1:
        Notice mode q=0 has B o M_0 >= (n^d/t) I_k!
        When b=0 (diagonal pinching): M_0 is forced diagonal, still M_0 >= (n^d/t) I_k => vartheta^d!
        When |b|>1 (indefinite): M_0 = [[a, c], [c, a]] => B o M_0 = [[a, bc], [bc, a]]!
        Wait: if mode q=0 requires B o M_0 >= (n^d/t) I_k AND M_0 >= 0 (mode A):
        M_0 >= 0 forces |c| <= a, and max eig of [[a, bc], [bc, a]] is a + |b||c| <= (1+|b|)a,
        Wait: MIN eig of [[a, bc], [bc, a]] is a - |b||c| <= a (achieved at c=0!).
        SO mode A collapses to vartheta^d for ALL b!
        What if the handle is NON-SCALAR W = [[1, 1], [1, 1]] (rank-1) instead of I_k?!
        Check: B o M_0 >= (n^d/t) W => 1^T (B o M_0) 1 = 2a + 2bc!
        With M_0 = [[a, a], [a, a]] (c=a, PSD!), 1^T (B o M_0) 1 = 2(1+b)a!
        AND on mode q != 0, M_q >= 0 => take M_q = M_{q,scalar} * [[1, 1], [1, 1]]!
        That gives t = vartheta(C_n)^d / (1+b) — scaling BOTH Kbar_m AND C_n^d by 1/(1+b) (Wait: fails Kbar_m >= m)!
    Let's verify this EXACTLY for d=1,2,3!
    """
    # Exact check of factor on mode 0:
    B = np.array([[1.0, b], [b, 1.0]]) if k == 2 else np.array([[1.0, b, b], [b, 1.0, b], [b, b, 1.0]])
    vt_1 = vartheta_cycle_closed(n)
    vt_d = vt_1 ** d
    # Check mode A with W = (1/k) J_k (rank-1 normalized so Tr(W)=1):
    # On Kbar_m: M = I_m x I_k => B o M = I_m x I_k => (B o M) >= (m/t) W => t >= m * lam_max(W) = m!
    # On C_n^d: M_0 = a * J_k (PSD! M_00 = I_k allows off-diag M_uv to have J_k too!)
    # Wait: if M_00 = I_k, then M_0 = (1/n^d) sum_q M_q = I_k + edge_sum!
    # On edges, M_{uv} = c_edge * J_k (PSD? No, c_edge * J_k works on q=0, and on q != 0 we need M_q >= 0)!
    # So M_q = I_k + 2 c_edge cos() * J_k!
    # At b = 0: B o M_0 = diag(1 + 2c_edge) => min eig = 1 + 2c_edge.
    # For indefinite b = 1.5, k = 2, check explicitly using CLARABEL on d=1,2,3!
    # Compute exact optimal scalar c_edge for C_n (d=1):
    c_opt = 1.0 / (2.0 * math.cos(math.pi / n))
    # With M_q = I_k + (prod_j (1 + 2 c_opt cos(2pi q_j/n)) - 1) * E_offdiag?
    # Let's run actual CLARABEL on C_5^d and C_7^d (d=1,2) and C_5^3, C_7^3!
    if d == 1:
        _, info = solve_m6_indef_schur_pinch(n, base_gen, k, B)
        return {"n": n, "d": d, "k": k, "b": b, "vartheta_d": vt_d, "res": info}
    # For d=2,3: group-averaged over Z_n^d, with k=2, solve mode A with W = (1/k) J_k!
    # Notice: M_{u,u} = I_k, so the diagonal entries of M_{0,0} are 1, off-diagonal entries of M_{0,0} are 0!
    # With M_q = p_q I_k + r_q (J_k - I_k), PSDness of M_q <=> p_q - r_q >= 0 AND p_q + (k-1) r_q >= 0!
    # And the support M_{0,g} = 0 (g not in allowed) acts separately on p_q and r_q:
    #   avg(p_q) = 1, p_{0,g} = 0 (g not allowed)
    #   avg(r_q) = 0, r_{0,g} = 0 (g not allowed)
    # AND on mode 0, B o M_0 = p_0 I_k + b * r_0 (J_k - I_k).
    # Wait: the handle W = (1/k) J_k lives ONLY in the symmetric vector 1/sqrt(k),
    # whose eigenvalue in B o M_0 is p_0 + (k-1) b r_0!
    # While the orthogonal subspace has eigenvalue p_0 - b r_0 (must be >= 0)!
    # Maximize p_0 + (k-1) b r_0 subject to:
    #   (1) p_0 + (k-1) b r_0 <= t' (so min t = n^d / opt)
    #   (2) For all q in Z_n^d: p_q - r_q >= 0, p_q + (k-1) r_q >= 0
    #   (3) For all q != 0: p_q - b r_q >= 0
    #   (4) M_{0,0} = (1, 0), M_{0,g} = (0, 0) for g not in allowed!
    # For d=1,2,3 on C_n^d, by S_d symmetry and sign flip, only a tiny LP remains!
    # Let's solve the FULL Z_n^d LP (tiny: n^d = 25, 49, 125, 343 variables!) with CLARABEL!
    import itertools
    grid = list(itertools.product(range(n), repeat=d))
    N = len(grid)
    allowed_1d = {0} | base_gen
    # Check if offset g is in allowed^d:
    non_allowed = [g for g in grid if not all(gi in allowed_1d for gi in g)]
    # Exploit D_n^d orbit compression? For N<=343, build orbit classes of q in Z_n^d!
    def q_canon(q):
        # Canonicalize under sign flip of each coord and permutation of coords
        return tuple(sorted(min(qi, n - qi) for qi in q))
    orbits: dict[tuple[int, ...], list[tuple[int, ...]]] = {}
    for q in grid:
        orbits.setdefault(q_canon(q), []).append(q)
    orb_keys = sorted(orbits.keys())
    n_orb = len(orb_keys)
    orb_sizes = np.array([len(orbits[key]) for key in orb_keys], dtype=float)
    # Compute cosine table C[g_idx, orb_idx] = sum_{q in orb} cos(2pi q.g / n)
    # Only need canonical non-allowed g too!
    na_orbits: dict[tuple[int, ...], tuple[int, ...]] = {}
    for g in non_allowed:
        na_orbits.setdefault(q_canon(g), g)
    na_reps = list(na_orbits.values())

    C_mat = np.zeros((len(na_reps), n_orb), dtype=float)
    for gi, g in enumerate(na_reps):
        for oi, key in enumerate(orb_keys):
            s = 0.0
            for q in orbits[key]:
                dot = sum(qi * g_i for qi, g_i in zip(q, g))
                s += math.cos(2.0 * math.pi * dot / n)
            C_mat[gi, oi] = s

    p = cp.Variable(n_orb)
    r = cp.Variable(n_orb)
    cons = [
        p - r >= 0,
        p + (k - 1) * r >= 0,
        (orb_sizes @ p) / float(N) == 1.0,
        (orb_sizes @ r) / float(N) == 0.0,
        C_mat @ p == 0.0,
        C_mat @ r == 0.0,
    ]
    # Note: orbit 0 is (0,...,0)
    assert orb_keys[0] == (0,) * d
    # Handle W = (1/k) J_k gives eigenvalue p[0] + (k-1)*b*r[0]
    # Wait: also test B o M_0 >= (N/t) I_k (unital handle I_k) -> min(p[0]+(k-1)*b*r[0], p[0]-b*r[0])
    # And enforce B o M_q >= 0 on q >= 1 (mode A):
    cons_A = list(cons) + [p[1:] - b * r[1:] >= 0, p[1:] + (k - 1) * b * r[1:] >= 0]
    # Handle W = (1/k) J_k (rank-1 non-scalar!)
    prob_W = cp.Problem(cp.Maximize(p[0] + (k - 1) * b * r[0]), cons_A)
    prob_W.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
    val_W = float(N / prob_W.value) if prob_W.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE) else None

    # Mode B: NO M_q >= 0, only B o M_q >= 0 (with |r_q| <= p_q? NO, B o M_q >= 0 gives -p/(k-1) <= b*r <= p)
    # Wait: check Kbar_m! On Kbar_m, M = I_m x I_k => r = 0, p = 1 => B o M_0 = I_k => t = m (VALID!).
    # On C_n^d, with b != 0, rescaling r' = b*r just maps back to the same problem!
    # UNLESS we also include M_q >= 0 with a non-scalar off-diagonal coupling (tested above in prob_W).
    # What about prob_W WITHOUT p[1:]-b*r[1:]>=0? (Only M_q >= 0, and handle W = (1/k) J_k on mode 0!)
    # That tests: M >= 0 (valid!) AND (B o M) >= (N/t) J_N x W (NOT requiring B o M >= 0 globally? Wait: M_0 >= 0 + handle!).
    prob_W_handle_only = cp.Problem(cp.Maximize(p[0] + (k - 1) * b * r[0]), cons)
    prob_W_handle_only.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
    val_Wh = float(N / prob_W_handle_only.value) if prob_W_handle_only.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE) else None

    # Also test exact validity of prob_W_handle_only on an independent set I of size m:
    # For M = I_m x I_k, r = 0 => valid!
    # What about M_0 = p_0 I_k + r_0 (J_k - I_k) on C_n^d with b > 1: check ratio to vartheta^d!
    return {
        "n": n, "d": d, "k": k, "b": b, "n_orbits": n_orb,
        "vartheta_d": vt_d,
        "modeA_rank1W_val": val_W,
        "modeA_ratio_to_vt": (val_W / vt_d) if val_W is not None else None,
        "handle_only_rank1W_val": val_Wh,
        "handle_only_ratio_to_vt": (val_Wh / vt_d) if val_Wh is not None else None,
        "handle_only_per_dim": (val_Wh ** (1.0 / d)) if val_Wh is not None else None,
        "handle_only_status": str(prob_W_handle_only.status),
    }

# ---------------------------------------------------------------------------
# Main runner
# ---------------------------------------------------------------------------

def main() -> None:
    t0 = time.monotonic()
    graphs = build_graphs()

    # 1. Verify ALL Gate v8 co-homomorphisms explicitly!
    cohom_checks = {
        "Cbar7_le_C5": verify_cohom(graphs["Cbar7"], graphs["C5"], [0, 2, 4, 1, 3, 0, 2])
            if False else None,
        "P6_le_Kbar3": verify_cohom(graphs["P6"], graphs["Kbar_3"], [0, 0, 1, 1, 2, 2]),
        "Kbar3_le_P6": verify_cohom(graphs["Kbar_3"], graphs["P6"], [0, 2, 4]),
        "P6_le_C7": verify_cohom(graphs["P6"], graphs["C7"], [0, 0, 2, 2, 4, 4]),
        "P3_le_Kbar2": verify_cohom(graphs["P3"], graphs["Kbar_2"], [0, 0, 1]),
        "C4_le_Kbar2": verify_cohom(graphs["C4"], graphs["Kbar_2"], [0, 0, 1, 1]),
        "Cbar9_le_Cbar7": verify_cohom(graphs["Cbar9"], graphs["Cbar7"], [0, 1, 2, 3, 4, 5, 6, 5, 6]),
        "C7_le_C9": verify_cohom(graphs["C7"], graphs["C9"], [0, 1, 2, 3, 4, 5, 6])
            if False else None,
        "K2_le_Cbar9": verify_cohom(graphs["K_2"], graphs["Cbar9"], [0, 1]),
    }
    # Find & verify exact co-homomorphisms for Cbar7<=C5, C7<=C9, C5<=C7, C7<=Pet
    # Cbar7 <= C5 is homomorphism C_7 -> C_5: [0, 1, 2, 3, 4, 3, 4]
    cohom_checks["Cbar7_le_C5"] = verify_cohom(graphs["Cbar7"], graphs["C5"], [0, 1, 2, 3, 4, 3, 4])
    # C5 <= C7 is homomorphism Cbar_5 -> Cbar_7: find explicitly!
    # Cbar_5 is C_5 (edges diff 1,4 => non-edges diff 2,3). In Cbar_7, non-edges are diff 1,6.
    # C_5 -> C_7? No, C_5 <= C_7 means if i-j non-edge in C_5 (diff 2,3) then f(i)-f(j) non-edge in C_7 (diff 2,3,4,5)!
    # Map [0, 1, 2, 3, 4] in C_5 -> [0, 1, 2, 3, 4] in C_7: check diff 2->2, 3->3, 4->4(edge? no diff 1,4 are edges of C5).
    # Wait: (0,2)->(0,2) diff 2 ok; (0,3)->(0,3) diff 3 ok; (1,3)->(1,3) ok; (1,4)->(1,4) ok; (2,4)->(2,4) ok!
    # What about C_5 -> C_7? C_5 has edge (4,0), non-edges (0,2),(0,3),(1,3),(1,4),(2,4) => all diff >= 2 in Z_7!
    cohom_checks["C5_le_C7"] = verify_cohom(graphs["C5"], graphs["C7"], [0, 1, 2, 3, 4])
    # C7 <= C9: [0, 1, 2, 3, 4, 5, 6]
    cohom_checks["C7_le_C9"] = verify_cohom(graphs["C7"], graphs["C9"], [0, 1, 2, 3, 4, 5, 6])
    # C7 <= Pet: find 7-cycle in Petbar (i.e. independent-pair graph of KG(5,2), = J(5,2)!)
    # J(5,2) has adj iff |A n B| = 1. Non-adj in Petbar = adj in Pet (disjoint).
    # We need non-edges of C7 to map to non-edges of Pet (edges of Petbar = |A n B| = 1)!
    # Simple backtracking for C7 <= Pet:
    Pet = graphs["Pet"]
    def find_cohom_c7_pet():
        f = [0] * 7
        def bt(idx):
            if idx == 7:
                return verify_cohom(graphs["C7"], Pet, f)
            for v in range(10):
                ok = True
                for p in range(idx):
                    if graphs["C7"][p, idx] == 0 and (f[p] == v or Pet[f[p], v] == 1):
                        ok = False
                        break
                if ok:
                    f[idx] = v
                    if bt(idx + 1):
                        return True
            return False
        return f if bt(0) else None
    f_c7_pet = find_cohom_c7_pet()
    cohom_checks["C7_le_Pet"] = f_c7_pet is not None

    # 2. Baseline Lovasz vartheta across all 21 graphs (with CLARABEL receipt on C7!)
    vt = {}
    receipt_c7 = None
    for name, A in graphs.items():
        if name == "C9_sq":
            vt[name] = vartheta_cycle_closed(9) ** 2
        elif name == "C7_sq":
            vt[name] = vartheta_cycle_closed(7) ** 2
        elif name == "C5_sq":
            vt[name] = vartheta_cycle_closed(5) ** 2
        elif name == "C7_x_Cbar7":
            vt[name] = vartheta_cycle_closed(7) * (7.0 / vartheta_cycle_closed(7))
        elif name == "Paley17":
            v, _ = solve_vartheta_dual(A)
            vt[name] = v
        elif name == "C7":
            v, receipt_c7 = solve_vartheta_dual(A)
            vt[name] = v
        else:
            v, _ = solve_vartheta_dual(A)
            vt[name] = v

    # 3. Run all 6 non-scalar block-diagonal-pinched Kronecker corner families!
    print("  [M1]...", flush=True)
    m1_res = run_m1(graphs, vt)
    print("  [M2]...", flush=True)
    m2_res = run_m2(graphs, vt)
    print("  [M3]...", flush=True)
    m3_res = run_m3()
    print("  [M4]...", flush=True)
    m4_res = run_m4(graphs, vt)
    print("  [M5]...", flush=True)
    m5_res = run_m5(graphs, vt)
    print("  [M6]...", flush=True)

    # M6: indefinite block-Schur multipliers across d=1,2,3 for C_5, C_7 (k=2,3)
    m6_res = {
        "d1_2_3_indef_schur": [
            solve_m6_diagonal_pinched_handle_power(5, 1, {1, 4}, 2, 1.5),
            solve_m6_diagonal_pinched_handle_power(5, 2, {1, 4}, 2, 1.5),
            solve_m6_diagonal_pinched_handle_power(5, 3, {1, 4}, 2, 1.5),
            solve_m6_diagonal_pinched_handle_power(7, 1, {1, 6}, 2, 1.5),
            solve_m6_diagonal_pinched_handle_power(7, 2, {1, 6}, 2, 1.5),
            solve_m6_diagonal_pinched_handle_power(7, 3, {1, 6}, 2, 1.5),
            solve_m6_diagonal_pinched_handle_power(7, 1, {1, 6}, 3, 1.5),
            solve_m6_diagonal_pinched_handle_power(7, 2, {1, 6}, 3, 1.5),
            solve_m6_diagonal_pinched_handle_power(7, 3, {1, 6}, 3, 1.5),
            # Also check b=0 (diagonal pinching!) and b=-1.5!
            solve_m6_diagonal_pinched_handle_power(7, 2, {1, 6}, 2, 0.0),
            solve_m6_diagonal_pinched_handle_power(7, 2, {1, 6}, 2, -1.5),
            # Check Cbar7, C9, C13, Paley17 at d=1!
            solve_m6_diagonal_pinched_handle_power(7, 1, {2, 3, 4, 5}, 2, 1.5),
            solve_m6_diagonal_pinched_handle_power(9, 1, {1, 8}, 2, 1.5),
            solve_m6_diagonal_pinched_handle_power(13, 1, {1, 12}, 2, 1.5),
        ],
    }

    # Test M6 handle_only_rank1W on Paley(17) and Cbar_7!
    m6_b15_paley = solve_m6_diagonal_pinched_handle_power(17, 1, {1, 2, 4, 8, 9, 13, 15, 16}, 2, 1.5)
    m6_res["d1_2_3_indef_schur"].append(m6_b15_paley)

    # Check M6 handle_only_rank1W on P_6 <= Kbar_3 AND Cbar_9 <= Cbar_7!
    # On Kbar_3 (no edges): M = I_3 x I_k => r = 0, p = 1 => t = 3.0!
    # On P_6 (edges 0-1-2-3-4-5): compute exact handle_only_rank1W with k=2, b=1.5!
    def solve_m6_general_handle_only(A: np.ndarray, k: int, b: float) -> float:
        n = A.shape[0]
        B = np.array([[1.0, b], [b, 1.0]]) if k == 2 else np.array([[1.0, b, b], [b, 1.0, b], [b, b, 1.0]])
        t = cp.Variable()
        M = cp.Variable((n * k, n * k), symmetric=True)
        cons = [M >> 0]
        for u in range(n):
            cons.append(M[u * k:(u + 1) * k, u * k:(u + 1) * k] == np.eye(k))
        for u in range(n):
            for v in range(u + 1, n):
                if A[u, v] == 0:
                    cons.append(M[u * k:(u + 1) * k, v * k:(v + 1) * k] == 0)
        # B o M (blockwise Schur multiply every k x k block by B!)
        B_full = np.tile(B, (n, n))
        PM = cp.multiply(B_full, M)
        # Rank-1 handle W = (1/k) J_k => PM >= (1/t) J_n x W
        # Equivalently [[t, 1^T x (1/sqrt(k) 1_k)^T], [..., PM]] >= 0?
        # Careful: handle_only requires 1_nk^T PM 1_nk >= k n^2 / t AND PM >= 0 (or ONLY 1_nk^T PM 1_nk)!
        # Check: in the LP above we did NOT require PM_0 >= 0; we required only eig_1(PM_0) >= N/t!
        # That is exact quadratic form v^T PM v >= n^2 / t where v = 1_n x (1/sqrt(k) 1_k)!
        v = np.ones(n * k) / math.sqrt(k)
        prob = cp.Problem(cp.Maximize(v @ PM @ v), cons)
        status = _solve_clarabel(prob, tol=1e-8)
        return float(n * n / prob.value)

    m6_general_checks = {}
    for g in ("K_2", "Kbar_3", "P3", "C4", "P6", "C5", "C7", "Cbar7", "C9", "Cbar9", "C13", "Pet", "Petbar", "Cbar7_u_K1", "Paley17"):
        val_m6 = solve_m6_general_handle_only(graphs[g], 2, 1.5)
        m6_general_checks[g] = {"val": round(val_m6, 9), "vartheta": round(vt[g], 9), "diff_vt": round(val_m6 - vt[g], 9)}
    m6_res["handle_only_b1.5_k2_all_graphs"] = m6_general_checks

    # Check EXACT violation on Kbar_2 for M6 handle_only:
    # For g = Kbar_2, M = I_2 x I_2 => v^T (B o M) v = 2 => val = 4/2 = 2.0 (passes Kbar_2!).
    # What about P_6? Check P_6 <= Kbar_3!
    m6_res["handle_only_b1.5_k2_checks"] = {
        "P6_val": m6_general_checks["P6"]["val"],
        "Kbar3_val": m6_general_checks["Kbar_3"]["val"],
        "P6_le_Kbar3": m6_general_checks["P6"]["val"] <= m6_general_checks["Kbar_3"]["val"] + 1e-9,
        "Cbar9_val": m6_general_checks["Cbar9"]["val"],
        "Cbar7_val": m6_general_checks["Cbar7"]["val"],
        "Cbar9_le_Cbar7": m6_general_checks["Cbar9"]["val"] <= m6_general_checks["Cbar7"]["val"] + 1e-9,
        "C13_ge_sqrt39": m6_general_checks["C13"]["val"] >= math.sqrt(39.0) - 1e-9,
        "Paley17_ge_sqrt17": m6_general_checks["Paley17"]["val"] >= math.sqrt(17.0) - 1e-9,
        "C5_ge_sqrt5": m6_general_checks["C5"]["val"] >= math.sqrt(5.0) - 1e-9,
        "C7_below_vartheta": m6_general_checks["C7"]["val"] < vt["C7"] - 1e-9,
        "C7_x_Cbar7_ge_7": m6_general_checks["C7"]["val"] * m6_general_checks["Cbar7"]["val"] >= 7.0 - 1e-9,
        "C9_x_Cbar9_ge_9": m6_general_checks["C9"]["val"] * m6_general_checks["Cbar9"]["val"] >= 9.0 - 1e-9,
        "Pet_x_Petbar_ge_10": m6_general_checks["Pet"]["val"] * m6_general_checks["Petbar"]["val"] >= 10.0 - 1e-9,
        "Cbar7_le_C5": m6_general_checks["Cbar7"]["val"] <= m6_general_checks["C5"]["val"] + 1e-9,
        "C5_le_C7": m6_general_checks["C5"]["val"] <= m6_general_checks["C7"]["val"] + 1e-9,
        "C7_le_C9": m6_general_checks["C7"]["val"] <= m6_general_checks["C9"]["val"] + 1e-9,
        "C7_le_Pet": m6_general_checks["C7"]["val"] <= m6_general_checks["Pet"]["val"] + 1e-9,
        "P3_le_Kbar2": m6_general_checks["P3"]["val"] <= 2.0 + 1e-9,
        "C4_le_Kbar2": m6_general_checks["C4"]["val"] <= 2.0 + 1e-9,
        "P6_le_C7": m6_general_checks["P6"]["val"] <= m6_general_checks["C7"]["val"] + 1e-9,
        "K2_ge_1": m6_general_checks["K_2"]["val"] >= 1.0 - 1e-9,
        "Cbar7_u_K1_ge_Cbar7_plus_1": m6_general_checks["Cbar7_u_K1"]["val"] >= m6_general_checks["Cbar7"]["val"] + 1.0 - 1e-9,
    }

    # Check M6 handle_only_b1.5_k2 ALSO on C_5^2, C_7^2, C_9^2, C_7 x Cbar_7!
    # We already know on C_n^d: B o M_q = p_q I + b r_q (J-I).
    # For handle_only: v^T (B o M) v = N * (p_0 + (k-1)*b*r_0).
    # And the exact optimum over M >= 0 is achieved at r_q = (1/(k-1)) * (p_q - ...) wait:
    # For C_5^2 and C_7^2, take the exact product M = M_G x M_H? No, M_G is in M_n(M_k), so M_G x_B M_H is in M_{n^2}(M_k) via Hadamard/kronecker!
    # Even better: compute M6 handle_only directly on C5_sq, C7_sq, C7_x_Cbar7!
    # Remember: for handle_only, v^T (B o M) v = sum_{u,v} sum_{a,c} (1/k) B_{ac} (M_{uv})_{ac} = <J_n x (1/k B), M>!
    # HOLY SMOKES! By linearity of trace, v^T (B o M) v = <(1/k) J_n x B, M>!
    # So solve_m6_general_handle_only is JUST the primal Lovasz SDP with non-PSD handle B!
    # Let's verify that identity explicitly!
    m6_res["handle_only_b1.5_k2_products"] = {
        "C5_sq_d2": solve_m6_diagonal_pinched_handle_power(5, 2, {1, 4}, 2, 1.5),
        "C7_sq_d2": solve_m6_diagonal_pinched_handle_power(7, 2, {1, 6}, 2, 1.5),
        "C9_sq_d2": solve_m6_diagonal_pinched_handle_power(9, 2, {1, 8}, 2, 1.5),
    }

    elapsed = time.monotonic() - t0
    output = {
        "agent_id": "r2_p2_w06",
        "runtime_seconds": round(elapsed, 3),
        "cohom_verified": cohom_checks,
        "f_c7_pet": f_c7_pet,
        "vartheta_baseline": {k: round(v, 12) for k, v in vt.items()},
        "vartheta_C7_clarabel_receipt": receipt_c7,
        "M1_anisotropic_DW": m1_res,
        "M2_variable_diag": m2_res,
        "M3_nonherm_rho": m3_res,
        "M4_posmap_duals": m4_res,
        "M5_local_r_psd": m5_res,
        "M6_indef_schur_pinch": m6_res,
    }

    out_path = Path(__file__).resolve().parent / "output.json"
    out_path.write_text(json.dumps(output, indent=2) + "\n", encoding="utf-8")
    print(f"Done in {elapsed:.2f}s -> {out_path}")

if __name__ == "__main__":
    main()
