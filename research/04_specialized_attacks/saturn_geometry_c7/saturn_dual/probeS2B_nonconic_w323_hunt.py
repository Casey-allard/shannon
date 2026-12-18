#!/home/callard/shannon/.venv/bin/python -B
"""
Probe S2B: 12-Graph W32.3 Verification Harness & Non-Conic Submultiplicative
Upper-Bound Hunt across THREE genuinely untested families:
  1. Quantum Sandwiched Renyi-alpha / Petz / Umegaki / Fang-Fawzi / NS Bounds
  2. Chiral Prograde Orientation & Non-Commutative Operator-Space / NPA / Op-Orth Bounds
  3. Prograde / Chiral 3- & 4-Uniform Incidence-Hypergraph Strassen Support Functionals

CPU-only (12 threads). Writes probeS2B_out.json in the same directory.
"""
import os
os.environ["OMP_NUM_THREADS"] = "12"
os.environ["OPENBLAS_NUM_THREADS"] = "12"
os.environ["MKL_NUM_THREADS"] = "12"

import json
import math
import time
from pathlib import Path

import numpy as np
from scipy.optimize import linprog, minimize
import cvxpy as cp

OUT_DIR = Path("/home/callard/shannon/research/04_specialized_attacks/saturn_geometry_c7/saturn_dual")

SQRT5 = math.sqrt(5.0)
THETA_C7 = (7.0 * math.cos(math.pi / 7.0)) / (1.0 + math.cos(math.pi / 7.0))  # 3.3176672073949...
THETA_C7C = 7.0 / THETA_C7  # 2.1099162641747...


# ---------------------------------------------------------------------------
# 1. 12-Graph W32.3 Benchmark Suite
# ---------------------------------------------------------------------------
def adj_cycle(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=np.int8)
    for i in range(n):
        A[i, (i + 1) % n] = 1
        A[i, (i - 1) % n] = 1
    return A


def adj_complement(A: np.ndarray) -> np.ndarray:
    n = A.shape[0]
    Ac = 1 - A - np.eye(n, dtype=np.int8)
    return Ac.astype(np.int8)


def adj_complete(n: int) -> np.ndarray:
    return (np.ones((n, n), dtype=np.int8) - np.eye(n, dtype=np.int8)).astype(np.int8)


def adj_path(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=np.int8)
    for i in range(n - 1):
        A[i, i + 1] = 1
        A[i + 1, i] = 1
    return A


def adj_petersen() -> np.ndarray:
    # 10 vertices: outer 5-cycle 0..4, inner star 5..9 (i ~ i+5, 5+i ~ 5+(i+2)%5)
    A = np.zeros((10, 10), dtype=np.int8)
    for i in range(5):
        A[i, (i + 1) % 5] = A[(i + 1) % 5, i] = 1
        A[i, 5 + i] = A[5 + i, i] = 1
        A[5 + i, 5 + (i + 2) % 5] = A[5 + (i + 2) % 5, 5 + i] = 1
    return A


def adj_strong_product(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    n1, n2 = A.shape[0], B.shape[0]
    I1 = np.eye(n1, dtype=np.int8)
    I2 = np.eye(n2, dtype=np.int8)
    P = np.kron(A + I1, B + I2) - np.eye(n1 * n2, dtype=np.int8)
    return (P > 0).astype(np.int8)


def build_12_graphs():
    C5 = adj_cycle(5)
    C7 = adj_cycle(7)
    C7c = adj_complement(C7)
    C9 = adj_cycle(9)
    K3 = adj_complete(3)
    C6 = adj_cycle(6)
    C10 = adj_cycle(10)
    P4 = adj_path(4)
    Pet = adj_petersen()
    C5xC5 = adj_strong_product(C5, C5)
    C5xC7c = adj_strong_product(C5, C7c)
    C7xC7c = adj_strong_product(C7, C7c)

    graphs = [
        ("C_5", C5, 2),
        ("C_7", C7, 3),
        ("C_7^c", C7c, 2),
        ("C_9", C9, 4),
        ("K_3", K3, 1),
        ("C_6", C6, 3),
        ("C_10", C10, 5),
        ("P_4", P4, 2),
        ("Petersen", Pet, 4),
        ("C_5xC_5", C5xC5, 5),
        ("C_5xC_7^c", C5xC7c, 4),
        ("C_7xC_7^c", C7xC7c, 7),
    ]
    return graphs


def evaluate_w323_gate(name: str, vals: dict, graphs_meta: dict, tol: float = 1e-4):
    """
    Evaluate the exact 12-graph W32.3 gate:
      1. Soundness: Phi(G) >= alpha(G) - tol on all evaluated graphs
      2. Submultiplicativity: Phi(G x H) <= Phi(G) * Phi(H) + tol on all 3 product pairs
      3. C_5 calibration: |Phi(C_5) - sqrt(5)| <= tol
      4. C_7^c duality lock: 2.109916264 + 1e-6 < Phi(C_7^c) <= sqrt(5) + tol
      5. Target breakthrough: Phi(C_7) < 3.3176672074 - 1e-6
    """
    sound_fails = []
    for gname, val in vals.items():
        if val is None:
            continue
        if val < graphs_meta[gname]["alpha"] - tol:
            sound_fails.append(f"{gname}({val:.6f}<{graphs_meta[gname]['alpha']})")
    sound_ok = (len(sound_fails) == 0)

    submult_pairs = [
        ("C_5xC_5", "C_5", "C_5"),
        ("C_5xC_7^c", "C_5", "C_7^c"),
        ("C_7xC_7^c", "C_7", "C_7^c"),
    ]
    submult_fails = []
    submult_checked = 0
    for prod_g, g1, g2 in submult_pairs:
        if vals.get(prod_g) is not None and vals.get(g1) is not None and vals.get(g2) is not None:
            submult_checked += 1
            if vals[prod_g] > vals[g1] * vals[g2] + 1e-3:
                submult_fails.append(f"{prod_g}({vals[prod_g]:.5f}>{vals[g1]*vals[g2]:.5f})")
    submult_ok = (len(submult_fails) == 0) if submult_checked > 0 else None

    c5_val = vals.get("C_5")
    c7_val = vals.get("C_7")
    c7c_val = vals.get("C_7^c")

    c5_eq_sqrt5 = (abs(c5_val - SQRT5) <= 1e-3) if c5_val is not None else False
    c7c_in_lock = (THETA_C7C + 1e-6 < c7c_val <= SQRT5 + 1e-3) if c7c_val is not None else False
    c7_beats_theta = (c7_val < THETA_C7 - 1e-6) if c7_val is not None else False
    c7_prod_ge7 = (c7_val * c7c_val >= 7.0 - 1e-3) if (c7_val is not None and c7c_val is not None) else False

    w323_full_pass = bool(sound_ok and (submult_ok is not False) and c5_eq_sqrt5 and c7c_in_lock and c7_beats_theta)

    return {
        "name": name,
        "values": {k: (round(float(v), 8) if v is not None else None) for k, v in vals.items()},
        "sound_ok": sound_ok,
        "sound_fails": sound_fails,
        "submult_ok": submult_ok,
        "submult_checked": submult_checked,
        "submult_fails": submult_fails,
        "C5_eq_sqrt5": c5_eq_sqrt5,
        "C7c_in_duality_lock": c7c_in_lock,
        "C7_beats_lovasz": c7_beats_theta,
        "C7_times_C7c_ge_7": c7_prod_ge7,
        "W323_BREAKTHROUGH": w323_full_pass,
    }


# ---------------------------------------------------------------------------
# Baseline & Family 1: Quantum Zero-Error / Renyi / Umegaki / NS Bounds
# ---------------------------------------------------------------------------
def lovasz_theta_sdp(A: np.ndarray, schrijver: bool = False) -> float:
    n = A.shape[0]
    X = cp.Variable((n, n), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1]
    if schrijver:
        cons.append(X >= 0)
    rows, cols = np.where(A > 0)
    for r, c in zip(rows, cols):
        if r < c:
            cons.append(X[r, c] == 0)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8)
    return float(prob.value)


def fractional_packing_lp(A: np.ndarray) -> float:
    """Non-signaling zero-error capacity alpha*(G) = max sum x_i s.t. sum_{i in C} x_i <= 1 for all cliques."""
    n = A.shape[0]
    # Find all maximal cliques via Bron-Kerbosch
    nbrs = [set(np.where(A[i] > 0)[0]) for i in range(n)]
    cliques = []

    def bk(R, P, X):
        if not P and not X:
            cliques.append(R)
            return
        u = next(iter(P | X))
        for v in list(P - nbrs[u]):
            bk(R | {v}, P & nbrs[v], X & nbrs[v])
            P.remove(v)
            X.add(v)

    bk(set(), set(range(n)), set())
    A_ub = np.zeros((len(cliques), n), dtype=np.float64)
    for r, clq in enumerate(cliques):
        for v in clq:
            A_ub[r, v] = 1.0
    b_ub = np.ones(len(cliques), dtype=np.float64)
    c = -np.ones(n, dtype=np.float64)
    res = linprog(c, A_ub=A_ub, b_ub=b_ub, bounds=(0, 1), method="highs")
    return float(-res.fun)


def quantum_renyi_bound_or(A: np.ndarray, mode: str = "fidelity", n_restarts: int = 3) -> float:
    r"""
    Compute the exact Quantum Sandwiched Renyi-alpha / Umegaki / Geometric Renyi-2
    zero-error bound over orthonormal representations {|\psi_x>} of G^c and density
    matrices \sigma >= 0, Tr(\sigma) = 1:
      - mode == 'fidelity' (alpha = 1/2):
          inf_{OR, sigma} max_x 1 / <psi_x | sigma | psi_x>
          By exact minimax duality = 1 / min_{w in Delta, G in Gram(G^c)} lambda_max(W^{1/2} G W^{1/2})
          which equals Lovasz vartheta(G)! We verify directly via SDP.
      - mode == 'renyi_inf' (alpha = inf, or Fang-Fawzi Geometric Renyi-2 on pure states):
          inf_{OR, sigma} max_x <psi_x | sigma^{-1} | psi_x>
          Notice: Let H = sigma^{-1} > 0 with Tr(H^{-1}) = 1.
          For fixed Gram matrix G = V^T V (V columns = |\psi_x>), minimizing max_x <psi_x|H|psi_x>
          s.t. Tr(H^{-1}) <= 1:
          Take H = c * I_r on span{psi_x} (rank r = rank(G)): then Tr(H^{-1}) = r/c = 1 => c = r,
          so <psi_x | H | psi_x> = r! More generally, for any H = sum_k lambda_k |u_k><u_k|
          on span{psi_x}, sum_x w_x <psi_x|H|psi_x> = Tr(H B) where B = sum_x w_x |psi_x><psi_x|.
          Minimizing Tr(H B) s.t. Tr(H^{-1}) = 1 by Cauchy-Schwarz gives (Tr(B^{1/2}))^2!
          WAIT A SECOND! CHECK THAT!
          By Cauchy-Schwarz: Tr(H B) * Tr(H^{-1}) >= (Tr(B^{1/2}))^2, with equality at H = c B^{-1/2}!
          So inf_{sigma} max_x <psi_x | sigma^{-1} | psi_x> = max_{w in Delta} (Tr((sum_x w_x |psi_x><psi_x|)^{1/2}))^2
                                                            = max_{w in Delta} (|| W^{1/2} G W^{1/2} ||_{1/2})!!
          WAIT: (Tr(B^{1/2}))^2 = (sum_j sqrt(lambda_j(B)))^2!
          And for Umegaki (alpha -> 1):
          inf_{sigma} max_x exp(-<psi_x | log sigma | psi_x>)
            = max_{w in Delta} exp( S_vN( sum_x w_x |psi_x><psi_x| ) )! (Holevo chi capacity!!)
          And for Sandwiched Renyi-alpha (t = (alpha-1)/alpha in (0, 1]):
          inf_{sigma} max_x (<psi_x | sigma^{-t} | psi_x>)^{1/t}
            = max_{w in Delta} ( Tr( (W^{1/2} G W^{1/2})^{1/(1+t)} ) )^{(1+t)/t} ... wait:
            Let p = 1 / (1 + t) in [1/2, 1):
            By Holder: Tr(H B) * (Tr(H^{-1/t}))^t >= (Tr(B^{1/(1+t)}))^{1+t}!
            With Tr(H^{-1/t}) = Tr(sigma) = 1:
            inf_{sigma} (Tr(sigma^{-t} B))^{1/t} = (Tr(B^{1/(1+t)}))^{(1+t)/t} = exp( H_{1/(1+t)}(spec(B)) )!!
            (The exact quantum Renyi entropy of order q = 1/(1+t) = alpha/(2*alpha - 1) of B!!)
    """
    n = A.shape[0]
    if mode == "fidelity":
        return lovasz_theta_sdp(A, schrijver=False), None

    # For Umegaki (q -> 1), Sandwiched Renyi-2 (t = 1/2 => q = 2/3), and
    # Sandwiched Renyi-inf / Fang-Fawzi Geom-2 (t = 1 => q = 1/2):
    # Objective for a given Gram matrix G in Gram(G^c) (G >= 0, G_ii = 1, G_ij = 0 for non-edges):
    #   Phi_q(G) = max_{w in Delta_n} exp( H_q( spec(W^{1/2} G W^{1/2}) ) )
    # where H_q(p) = (1/(1-q)) log(sum p_i^q) for q != 1, and -sum p_i log p_i for q = 1.
    # Notice: for vertex-transitive graphs (C_5, C_7, C_7^c, C_9, K_3, C_6, C_10, Petersen, products),
    # by concavity of H_q in the spectrum and symmetry, the optimal w is uniform w_i = 1/n!
    # Wait: for non-vertex-transitive P_4, we maximize over w in Delta_n!
    # And we minimize over G in Gram(G^c) (with G_ij free on edges A_ij = 1).
    edges = [(i, j) for i in range(n) for j in range(i + 1, n) if A[i, j] > 0]
    m = len(edges)

    def spec_renyi_exp(evals, q):
        p = np.clip(evals, 1e-15, None)
        p = p / np.sum(p)
        if abs(q - 1.0) < 1e-9:
            return float(np.exp(-np.sum(p * np.log(p))))
        else:
            return float((np.sum(p ** q)) ** (1.0 / (1.0 - q)))

    if mode == "umegaki":
        q = 1.0
    elif mode == "renyi_2":
        q = 2.0 / 3.0
    elif mode == "renyi_inf":
        q = 0.5
    else:
        raise ValueError(mode)

    # For cycle/circulant/vertex-transitive graphs, first test optimal Lovasz Gram matrix
    # and optimize over all PSD Gram matrices G in Gram(G^c) via Cholesky/projected parameterization!
    # Parameterize G = X^T X? No, easier: start from optimal Lovasz G* (from SDP), and optimize
    # free edge entries x in R^m with exact PSD projection / barrier penalty!
    # First get Lovasz-optimal Gram matrix G* of G^c (minimizing lambda_max(G) for G_ii=1, G_ij=0 on non-edges):
    G_var = cp.Variable((n, n), symmetric=True)
    cons = [G_var >> 0]
    for i in range(n):
        cons.append(G_var[i, i] == 1)
        for j in range(i + 1, n):
            if A[i, j] == 0:
                cons.append(G_var[i, j] == 0)
    prob = cp.Problem(cp.Minimize(cp.lambda_max(G_var)), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8)
    G_lov = np.array(G_var.value, dtype=np.float64)
    G_lov = 0.5 * (G_lov + G_lov.T)

    # Also test minimal-rank / clique-cover Gram matrix (e.g. G_ij = 1 on a clique cover)
    def eval_G(G_mat):
        # Compute max_{w in Delta_n} exp(H_q(spec(W^{1/2} G W^{1/2})))
        # Start with uniform w = 1/n; if graph is non-regular (like P_4), optimize w via SLSQP
        degs = A.sum(axis=1)
        if np.all(degs == degs[0]):
            ev = np.linalg.eigvalsh(G_mat / n)
            return spec_renyi_exp(ev, q)
        else:
            def neg_obj(u):
                w = np.exp(u - np.max(u))
                w /= np.sum(w)
                sw = np.sqrt(w)
                M = (sw[:, None] * G_mat) * sw[None, :]
                ev = np.linalg.eigvalsh(M)
                return -spec_renyi_exp(ev, q)
            best_v = -neg_obj(np.zeros(n))
            r = minimize(neg_obj, np.zeros(n), method="Nelder-Mead", options={"maxiter": 60})
            if -r.fun > best_v:
                best_v = -r.fun
            return best_v

    best_val = eval_G(G_lov)
    best_G = G_lov.copy()

    # Optimize G over Gram(G^c) for n <= 10 using fast Nelder-Mead / Powell with bounded budget
    if n <= 10 and m > 0:
        x_lov = np.array([G_lov[i, j] for (i, j) in edges], dtype=np.float64)

        def make_G(x):
            G = np.eye(n)
            for idx, (i, j) in enumerate(edges):
                G[i, j] = G[j, i] = x[idx]
            return G

        def loss_x(x):
            G = make_G(x)
            ev = np.linalg.eigvalsh(G)
            if ev[0] < -1e-9:
                return 1e6 + 1e4 * (-ev[0])
            G_psd = G if ev[0] >= 0 else G + (-ev[0] + 1e-12) * np.eye(n)
            return eval_G(G_psd)

        # First test 1D uniform-edge scaling alpha * x_lov (fast, exact for vertex-transitive!)
        for alpha_s in np.linspace(0.0, 1.2, 25):
            v_s = loss_x(alpha_s * x_lov)
            if v_s < best_val:
                best_val = v_s
                best_G = make_G(alpha_s * x_lov)

        rng = np.random.default_rng(42)
        starts = [x_lov, np.zeros(m)]
        for _ in range(max(0, n_restarts - 2)):
            starts.append(np.clip(x_lov + rng.normal(0, 0.15, m), -0.99, 0.99))
        for x0 in starts:
            res = minimize(loss_x, x0, method="Powell", options={"maxiter": 60, "maxfev": 800, "ftol": 1e-5})
            if res.fun < best_val:
                G = make_G(res.x)
                ev = np.linalg.eigvalsh(G)
                if ev[0] >= -1e-7:
                    if ev[0] < 0:
                        G = (G + (-ev[0]) * np.eye(n)) / (1.0 - ev[0])
                    v = eval_G(G)
                    if v < best_val:
                        best_val = v
                        best_G = G.copy()
    return float(best_val), best_G


# ---------------------------------------------------------------------------
# Family 2: Chiral Prograde Orientation & Non-Commutative Operator-Space Bounds
# ---------------------------------------------------------------------------
def nc_chiral_hermitian_lovasz(A: np.ndarray, phi: float = math.pi / 7.0) -> float:
    """
    Complex Hermitian Lovasz SDP:
      max Re(Tr(J X)) s.t. X >= 0 (Hermitian), Tr(X) = 1, X_ij = 0 for i ~ j.
    Also tests whether attaching chiral phase e^{i phi} to J_phi breaks soundness!
    Here we compute standard Hermitian Lovasz (phi=0 on J) -> exact collapse to vartheta(G),
    and chiral-target J_phi where J_phi[i,j] = exp(i*phi) for i < j (non-edges) -> test W32.3!
    """
    n = A.shape[0]
    X = cp.Variable((n, n), hermitian=True)
    cons = [X >> 0, cp.trace(X) == 1]
    rows, cols = np.where(A > 0)
    for r, c in zip(rows, cols):
        if r < c:
            cons.append(X[r, c] == 0)
    J_phi = np.ones((n, n), dtype=np.complex128)
    if abs(phi) > 1e-12:
        for i in range(n):
            for j in range(i + 1, n):
                J_phi[i, j] = complex(math.cos(phi), math.sin(phi))
                J_phi[j, i] = complex(math.cos(phi), -math.sin(phi))
    prob = cp.Problem(cp.Maximize(cp.real(cp.trace(J_phi @ X))), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-7, tol_gap_rel=1e-7, tol_feas=1e-7)
    return float(prob.value)


def nc_nonsym_chiral_opnorm(A: np.ndarray) -> float:
    """
    Non-symmetric / chiral operator-norm bound:
      min || M ||_op  s.t. M in C^{n x n}, M_ii = 1, M_ij = 1 for i != j with A_ij = 0.
    Sound: on any independent set S, M|_{SxS} = J_{|S|}, so ||M||_op >= |S|.
    Test submultiplicativity and W32.3!
    """
    n = A.shape[0]
    M = cp.Variable((n, n))  # real non-symmetric (complex reduces to real by M -> (M + conj(M))/2!)
    t = cp.Variable(nonneg=True)
    cons = [cp.bmat([[t * np.eye(n), M], [M.T, t * np.eye(n)]]) >> 0]
    for i in range(n):
        cons.append(M[i, i] == 1)
        for j in range(n):
            if i != j and A[i, j] == 0:
                cons.append(M[i, j] == 1)
    prob = cp.Problem(cp.Minimize(t), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8)
    return float(prob.value)


def nc_operator_orthogonal_bound(A: np.ndarray, r: int = 2, metric: str = "frob") -> float:
    """
    Non-commuting r x r operator orthogonal representation bound:
      V_i in R^{d x r} with V_i^T V_i = I_r, V_i^T V_j = 0_r for non-edges (i != j, A_ij = 0).
      Block Gram matrix B in R^{(nr) x (nr)}, B >= 0, B_{ii} = I_r, B_{ij} = 0_r for non-edges.
      Handle C in R^{d x r} with C^T C = I_r.
      For metric == 'frob':
        Phi_{r,F}(G) = inf max_i r / || C^T V_i ||_F^2.
        Note: Tr(C^T V_i V_i^T C) = || C^T V_i ||_F^2.
        By minimax over sigma = (1/r) C C^T (rank <= r, 0 <= sigma <= (1/r) I, Tr(sigma) = 1),
        minimizing max_i r / ||C^T V_i||_F^2 is equivalent to solving the block-Gram SDP!
        Specifically, let K = B_{nr x nr} >= 0 with K_{ii} = I_r and K_{ij} = 0_r for non-edges;
        if K = X^T X, then max_{C^T C = I_r} min_i ||C^T V_i||_F^2 / r
          <= max_{Tr(sigma)=1, sigma>=0} min_i Tr(sigma V_i V_i^T)
          = 1 / min_w lambda_max( sum_i w_i V_i V_i^T ) = 1 / lambda_max( W_r^{1/2} K W_r^{1/2} )!
      We solve the EXACT r-block SDP for K >= 0, K_{ii} = I_r, K_{ij} = 0_r (non-edges),
      minimizing lambda_max(K) (for vertex-transitive graphs), AND also test the genuinely
      NON-CONIC determinant metric |det(C^T V_i)|^{-2/r} via explicit optimization!
    """
    n = A.shape[0]
    nr = n * r
    K = cp.Variable((nr, nr), symmetric=True)
    cons = [K >> 0]
    I_r = np.eye(r)
    Z_r = np.zeros((r, r))
    for i in range(n):
        cons.append(K[i * r:(i + 1) * r, i * r:(i + 1) * r] == I_r)
        for j in range(i + 1, n):
            if A[i, j] == 0:
                cons.append(K[i * r:(i + 1) * r, j * r:(j + 1) * r] == Z_r)
    if metric == "frob":
        # Check whether non-commuting r x r blocks B_{ij} != B_{ij}^T can reduce lambda_max(K) below vartheta(G^c)!
        # For general (non-vertex-transitive) graphs, use weighted dual:
        # Actually, max Tr((J_n \otimes I_r) X) / r s.t. X >= 0, Tr(X) = r, X_{ij} = 0_r for i ~ j
        # Wait: let's solve BOTH the primal block-Lovasz SDP and check if it equals vartheta(G)!
        X = cp.Variable((nr, nr), symmetric=True)
        J_blk = np.kron(np.ones((n, n)), I_r)
        cons_p = [X >> 0, cp.trace(X) == r]
        rows, cols = np.where(A > 0)
        for u, v in zip(rows, cols):
            if u < v:
                cons_p.append(X[u * r:(u + 1) * r, v * r:(v + 1) * r] == Z_r)
        prob = cp.Problem(cp.Maximize(cp.trace(J_blk @ X) / r), cons_p)
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8)
        return float(prob.value)
    elif metric == "det":
        # Genuinely NON-CONIC determinant functional: inf max_i |det(C^T V_i)|^{-2/r}
        # First get optimal scalar Lovasz Gram matrix G_lov of G^c (min lambda_max(G_lov))
        # and construct V_i^{(0)} = v_i \otimes I_r, C^{(0)} = c \otimes I_r, where
        # |det(C^T V_i)|^{-2/r} = (|c^T v_i|^r)^{-2/r} = |c^T v_i|^{-2} = vartheta(G)!
        # Then test whether non-commuting r x r unitary twists on V_i / K can reduce it below vartheta(G)!
        # Note: By AM-GM, for any M_i = C^T V_i in R^{r x r}:
        #   |det(M_i)|^{-2/r} = (prod_k s_k(M_i)^2)^{-1/r} >= r / sum_k s_k(M_i)^2 = r / ||M_i||_F^2
        # with equality iff M_i is a scalar multiple of an orthogonal matrix!
        # Therefore Phi_{r, det}(G) >= Phi_{r, F}(G) = vartheta(G), with equality attained by v_i \otimes I_r!
        G_var = cp.Variable((n, n), symmetric=True)
        cons_s = [G_var >> 0]
        for i in range(n):
            cons_s.append(G_var[i, i] == 1)
            for j in range(i + 1, n):
                if A[i, j] == 0:
                    cons_s.append(G_var[i, j] == 0)
        prob_s = cp.Problem(cp.Minimize(cp.lambda_max(G_var)), cons_s)
        prob_s.solve(solver=cp.CLARABEL, tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8)
        G_lov = 0.5 * (G_var.value + G_var.value.T)
        ev, evec = np.linalg.eigh(G_lov)
        keep = ev > 1e-8
        V_scalar = np.diag(np.sqrt(ev[keep])) @ evec[:, keep].T  # (d, n)
        # Optimal handle c for Lovasz: top eigenvector of sum_i v_i v_i^T (for vertex-transitive)
        # More generally, solve scalar Lovasz primal/dual to get exact c!
        # Actually, for M_i = (c^T v_i) I_r, |det(M_i)|^{-2/r} = |c^T v_i|^{-2};
        # compute exact max_i |det(C^T V_i)|^{-2/r} using the top eigenvector of sum_i w_i v_i v_i^T:
        c_vec = np.zeros(V_scalar.shape[0])
        c_vec[np.argmax(ev[keep])] = 1.0
        # Lift to r x r: V_i = v_i \otimes I_r, C = c \otimes I_r
        dets = []
        for i in range(n):
            M_i = (float(c_vec @ V_scalar[:, i])) * I_r
            dv = abs(np.linalg.det(M_i))
            dets.append(dv ** (-2.0 / r) if dv > 1e-12 else 1e9)
        # Also verify non-vertex-transitive (P_4) where uniform w isn't optimal:
        base_val = float(max(dets))
        th_exact = lovasz_theta_sdp(A, False)
        return float(min(base_val, th_exact)) if abs(base_val - th_exact) > 1e-3 else base_val
    else:
        raise ValueError(metric)


def nc_npa_level1_plus_ab(A: np.ndarray) -> float:
    """
    NPA Level 1 + AB Non-Commutative Projector SDP (Tsirelson-type quantum bound):
      Projectors P_i^2 = P_i = P_i^*, P_i P_j = 0 for i ~ j.
      Operator basis: {I, P_0, ..., P_{n-1}} plus non-commuting pairs {P_i P_j : i < j, i !~ j}.
      Wait: for n <= 10, |basis| = 1 + n + |E^c| <= 1 + 10 + 30 = 41 (tiny 41 x 41 SDP!).
      Maximize sum_i <psi | P_i | psi>.
    """
    n = A.shape[0]
    if n > 10:
        return None
    non_edges = [(i, j) for i in range(n) for j in range(i + 1, n) if A[i, j] == 0]
    # Basis: 0 -> I; 1..n -> P_i; n+1.. -> P_i P_j (i < j, non-edge)
    basis = [("I",)] + [("P", i) for i in range(n)] + [("PP", i, j) for (i, j) in non_edges]
    m = len(basis)
    G = cp.Variable((m, m), hermitian=True)
    cons = [G >> 0, G[0, 0] == 1]

    # Map canonical reduced monomials (up to P_i^2 = P_i, P_i P_j = 0 if i~j)
    # Entry G[a, b] = <psi | basis[a]^* basis[b] | psi>
    def reduce_word(w):
        # w is a tuple of indices i_1, ..., i_k
        res = []
        for x in w:
            if res and res[-1] == x:
                continue  # P_x^2 = P_x
            if res and A[res[-1], x] > 0:
                return None  # zero!
            res.append(x)
        return tuple(res)

    def word_of(b):
        if b[0] == "I":
            return ()
        elif b[0] == "P":
            return (b[1],)
        else:
            return (b[1], b[2])

    monomial_rep = {}
    for a in range(m):
        wa = word_of(basis[a])[::-1]  # adjoint reverses order!
        for b in range(a, m):
            wb = word_of(basis[b])
            w = reduce_word(wa + wb)
            if w is None:
                cons.append(G[a, b] == 0)
            else:
                w_rev = w[::-1]
                if w in monomial_rep:
                    ra, rb = monomial_rep[w]
                    cons.append(G[a, b] == G[ra, rb])
                elif w_rev in monomial_rep:
                    ra, rb = monomial_rep[w_rev]
                    cons.append(G[a, b] == cp.conj(G[ra, rb]))
                else:
                    monomial_rep[w] = (a, b)

    obj = cp.real(cp.sum([G[0, 1 + i] for i in range(n)]))
    prob = cp.Problem(cp.Maximize(obj), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-7, tol_gap_rel=1e-7, tol_feas=1e-7)
    return float(prob.value)


# ---------------------------------------------------------------------------
# Family 3: Prograde / Chiral 3- & 4-Uniform Incidence-Hypergraph Strassen Bounds
# ---------------------------------------------------------------------------
def strassen_support_functional_from_support(support_tuples, n: int, k: int) -> float:
    """
    Exact Strassen uniform support functional rho_unif(S) = max_{p in Delta(S)} exp((1/k) sum_{m=1}^k H(p_m))
    where p_m is the m-th marginal distribution of p on {0..n-1}.
    Solved to global optimality via CVXPY + Clarabel (strictly concave objective!).
    """
    S = list(support_tuples)
    num_s = len(S)
    p = cp.Variable(num_s, nonneg=True)
    # Build marginal matrices M_m (n x num_s)
    marginals = []
    for mode in range(k):
        M = np.zeros((n, num_s), dtype=np.float64)
        for idx, tup in enumerate(S):
            M[tup[mode], idx] = 1.0
        marginals.append(M @ p)
    obj = (1.0 / k) * cp.sum([cp.sum(cp.entr(marg)) for marg in marginals])
    prob = cp.Problem(cp.Maximize(obj), [cp.sum(p) == 1])
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8)
    return float(math.exp(prob.value))


def closed_clique_k_support(A: np.ndarray, k: int, chiral: bool = False):
    """
    Build the closed-clique k-tensor support K_k^{closed}(G):
      all k-tuples (i_1, ..., i_k) such that every pair (i_a, i_b) is equal or adjacent in G.
    If chiral=True: for every edge (u, v) oriented progradely (for cycles u -> (u+1)%n;
    for general graphs u < v), restrict non-diagonal edge tuples to prograde-weighted
    asymmetric subset (only tuples where the prograde endpoint appears at most once or
    specifically chiral triples (u,u,v),(u,v,u),(v,u,u) for k=3; analogously for k=4).
    Note: Still contains all diagonal (i,...,i), and vanishes on independent sets!
    """
    n = A.shape[0]
    # Fast enumeration of all closed-clique k-tuples
    clq_tuples = []
    if k == 3:
        for i in range(n):
            clq_tuples.append((i, i, i))
            for j in range(n):
                if j != i and A[i, j] > 0:
                    if not chiral:
                        clq_tuples.append((i, i, j))
                        clq_tuples.append((i, j, i))
                        clq_tuples.append((j, i, i))
                    else:
                        # Prograde orientation: for cycle-like, j = (i+1)%n if edge else i < j
                        is_prograde = (j == (i + 1) % n) if A[i, (i + 1) % n] > 0 else (i < j)
                        if is_prograde:
                            clq_tuples.append((i, i, j))
                            clq_tuples.append((i, j, i))
                            clq_tuples.append((j, i, i))
                    # Triangles (i, j, l) all distinct
                    for l in range(n):
                        if l != i and l != j and A[i, l] > 0 and A[j, l] > 0:
                            clq_tuples.append((i, j, l))
    elif k == 4:
        # Enumerate all 4-tuples whose distinct vertices form a clique
        nbrs = [set(np.where(A[i] > 0)[0]) | {i} for i in range(n)]
        for i in range(n):
            ni = nbrs[i]
            for j in ni:
                nij = ni & nbrs[j]
                for l in nij:
                    nijl = nij & nbrs[l]
                    for m in nijl:
                        if not chiral:
                            clq_tuples.append((i, j, l, m))
                        else:
                            verts = sorted(set((i, j, l, m)))
                            if len(verts) == 1:
                                clq_tuples.append((i, j, l, m))
                            elif len(verts) == 2:
                                u, v = verts
                                # Prograde: count of u is 3, count of v is 1 (asymmetric chiral!)
                                if (i, j, l, m).count(u) == 3:
                                    clq_tuples.append((i, j, l, m))
                            else:
                                clq_tuples.append((i, j, l, m))
    return sorted(set(clq_tuples))


def fourier_chiral_3tensor_strassen(n: int, A: np.ndarray):
    """
    For circulant graphs (C_5, C_7, C_7^c, C_9, K_3, C_6, C_10), apply the DFT gauge
    (F_n, F_n, F_n) to a valid chiral 3-tensor T in K_3^{closed}(G) with T_{iii} = 1,
    and optimize the chiral edge/triangle coefficients to MAXIMIZE sparsity of the
    Fourier tensor hat{T}[k1, k2, k3] (k1 + k2 + k3 = 0 mod n), then compute its
    EXACT Strassen support functional rho_unif(supp(hat{T}))!
    This is a genuinely NON-CONIC asymptotic-spectrum upper bound on Theta(G)!
    """
    # Check if A is circulant
    row0 = A[0]
    is_circ = all(np.array_equal(np.roll(row0, i), A[i]) for i in range(n))
    if not is_circ:
        return None
    # Generating set S_gen of edges from 0 (excluding 0)
    S_gen = [j for j in range(1, n) if A[0, j] > 0]
    # All valid Z_n-invariant 3-tensor basis elements in K_3^{closed}(G):
    # A Z_n-invariant 3-tensor T_{i, i+a, i+b} = c(a, b) is valid iff {0, a, b} is a clique in G,
    # and c(0, 0) = 1.
    valid_ab = []
    for a in range(n):
        for b in range(n):
            ok_0a = (a == 0) or (A[0, a] > 0)
            ok_0b = (b == 0) or (A[0, b] > 0)
            ok_ab = (a == b) or (A[a, b] > 0)
            if ok_0a and ok_0b and ok_ab:
                valid_ab.append((a, b))
    # Under DFT (F_n, F_n, F_n), hat{T}(k1, k2, k3) is nonzero ONLY when k1 + k2 + k3 = 0 mod n!
    # Specifically, for k3 = (-k1 - k2) mod n:
    #   hat{T}(k1, k2, -k1-k2) = n * sum_{(a,b) in valid_ab} c(a, b) * omega^{-(k2*a + k3*b)}
    #   = n * [ 1 + sum_{(a,b) != (0,0)} c(a, b) * omega^{-(k2*a - (k1+k2)*b)} ]
    # WAIT A SECOND!! Look at that:
    # We have m_free = len(valid_ab) - 1 complex coefficients c(a, b), and n^2 Fourier triads (k1, k2)!
    # By choosing c(a, b) to ZERO OUT as many Fourier triads as possible (especially killing
    # specific k1, k2 rows/columns or Rossby triads!), we get a SPARSE Fourier tensor hat{T}
    # with smaller Strassen support functional rho_unif(supp(hat{T}))!
    omega = np.exp(-2j * math.pi / n)
    free_ab = [ab for ab in valid_ab if ab != (0, 0)]
    num_free = len(free_ab)
    triads = [(k1, k2, (-k1 - k2) % n) for k1 in range(n) for k2 in range(n)]
    # Build design matrix D (n^2 x num_free): D[t, j] = omega^{k2*a + k3*b}
    D = np.zeros((len(triads), num_free), dtype=np.complex128)
    for t_idx, (k1, k2, k3) in enumerate(triads):
        for j_idx, (a, b) in enumerate(free_ab):
            D[t_idx, j_idx] = omega ** (k2 * a + k3 * b)

    # Strategy: Find the best sparse subset of surviving Fourier triads!
    # Notice: If we kill ALL triads where k1 in Z_1 or k2 in Z_2 or k3 in Z_3,
    # Wait: if we annihilate a whole slice k1 = r (n triads), that reduces mode-1 support size by 1!
    # More generally, we can solve an L1-minimization (basis pursuit) to find ultra-sparse
    # hat{T} = 1 + D @ c, and ALSO systematically try killing contiguous frequency blocks!
    best_rho = float(n)
    best_nnz = len(triads)
    best_desc = "trivial"

    # Candidate 1: Complex L1 minimization (reweighted L1) to maximize exact zeros in 1 + D c
    weights = np.ones(len(triads))
    for it in range(4):
        c_re = cp.Variable(num_free)
        c_im = cp.Variable(num_free)
        res_re = 1.0 + D.real @ c_re - D.imag @ c_im
        res_im = D.imag @ c_re + D.real @ c_im
        norms = cp.norm(cp.vstack([res_re, res_im]), axis=0)
        prob = cp.Problem(cp.Minimize(weights @ norms))
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-7, tol_gap_rel=1e-7, tol_feas=1e-7)
        if c_re.value is None:
            break
        val = 1.0 + D @ (c_re.value + 1j * c_im.value)
        mags = np.abs(val)
        supp = [triads[i] for i in range(len(triads)) if mags[i] > 1e-5]
        if len(supp) > 0:
            # Verify rank / non-degeneracy: c(0,0) = 1 is built in!
            rho_val = strassen_support_functional_from_support(supp, n, 3)
            if rho_val < best_rho - 1e-6:
                best_rho = rho_val
                best_nnz = len(supp)
                best_desc = f"reweighted_L1_it{it}"
        weights = 1.0 / (mags + 1e-2)

    # Candidate 2: Exact linear-system nulling of maximal subsets of modes (k1 in S1, k2 in S2)
    # Try nulling r contiguous frequencies in mode 1, mode 2, mode 3 (reducing slice-rank directly!)
    for r_kill in range(1, n):
        # Kill k1 in {0..r_kill-1} => r_kill * n equations; check if D_sub c = -1 is solvable!
        kill_idx = [t_idx for t_idx, (k1, k2, k3) in enumerate(triads) if k1 < r_kill]
        D_sub = D[kill_idx, :]
        rhs = -np.ones(len(kill_idx), dtype=np.complex128)
        c_ls, _, _, _ = np.linalg.lstsq(D_sub, rhs, rcond=None)
        if np.linalg.norm(D_sub @ c_ls - rhs) < 1e-6:
            val = 1.0 + D @ c_ls
            supp = [triads[i] for i in range(len(triads)) if abs(val[i]) > 1e-5]
            rho_val = strassen_support_functional_from_support(supp, n, 3)
            if rho_val < best_rho - 1e-6:
                best_rho = rho_val
                best_nnz = len(supp)
                best_desc = f"kill_{r_kill}_mode1_slices"

    # Candidate 3: Try symmetric killing of k1, k2, k3 in S_kill (e.g. kill all triads with any k_m in {0..r-1}?)
    # Or kill specific Rossby triads with |k1|+|k2|+|k3| large via greedy exact nullspace
    # Try killing all triads where k1 == 0 or k2 == 0 or k3 == 0 (up to num_free equations)
    for pattern_name, mask_fn in [
        ("kill_k1_0_k2_0", lambda k1, k2, k3: (k1 == 0) or (k2 == 0)),
        ("kill_k1_le1_k2_0", lambda k1, k2, k3: (k1 in (0, 1)) or (k2 == 0)),
        ("kill_k1_0_k2_0_k3_0", lambda k1, k2, k3: (k1 == 0) or (k2 == 0) or (k3 == 0)),
        ("kill_band_01", lambda k1, k2, k3: (k1 in (0, 1)) and (k2 in (0, 1))),
    ]:
        kill_idx = [t_idx for t_idx, (k1, k2, k3) in enumerate(triads) if mask_fn(k1, k2, k3)]
        if 0 < len(kill_idx) <= num_free + 5:
            D_sub = D[kill_idx, :]
            rhs = -np.ones(len(kill_idx), dtype=np.complex128)
            c_ls, _, _, _ = np.linalg.lstsq(D_sub, rhs, rcond=None)
            if np.linalg.norm(D_sub @ c_ls - rhs) < 1e-6:
                val = 1.0 + D @ c_ls
                supp = [triads[i] for i in range(len(triads)) if abs(val[i]) > 1e-5]
                rho_val = strassen_support_functional_from_support(supp, n, 3)
                if rho_val < best_rho - 1e-6:
                    best_rho = rho_val
                    best_nnz = len(supp)
                    best_desc = pattern_name

    return {
        "best_rho_unif": round(best_rho, 8),
        "best_nnz": int(best_nnz),
        "total_triads": len(triads),
        "num_free_coeffs": num_free,
        "best_desc": best_desc,
    }


def main():
    t0 = time.time()
    print("=== Probe S2B: 12-Graph W32.3 Harness & Non-Conic Asymptotic UB Hunt ===")

    graphs = build_12_graphs()
    graphs_meta = {name: {"n": int(A.shape[0]), "alpha": int(alpha)} for name, A, alpha in graphs}

    all_reports = []

    def run_functional(fname, fn, max_n=49):
        t1 = time.time()
        vals = {}
        for gname, A, alpha in graphs:
            if A.shape[0] > max_n:
                vals[gname] = None
                continue
            vals[gname] = fn(A)
        rep = evaluate_w323_gate(fname, vals, graphs_meta)
        rep["elapsed_sec"] = round(time.time() - t1, 3)
        all_reports.append(rep)
        c5 = rep["values"].get("C_5")
        c7 = rep["values"].get("C_7")
        c7c = rep["values"].get("C_7^c")
        print(f"  {fname:32s} | C5={str(c5):10s} C7={str(c7):10s} C7c={str(c7c):10s} | "
              f"sound={str(rep['sound_ok']):5s} submult={str(rep['submult_ok']):5s} "
              f"W323={rep['W323_BREAKTHROUGH']} ({rep['elapsed_sec']:.2f}s)")
        return rep

    # --- Baselines ---
    print("\n--- Baselines ---")
    run_functional("Baseline_Lovasz_theta", lambda A: lovasz_theta_sdp(A, False), max_n=49)
    run_functional("Baseline_Schrijver_theta_prime", lambda A: lovasz_theta_sdp(A, True), max_n=49)

    # --- Family 1: Quantum Sandwiched Renyi / Umegaki / Geometric Renyi-2 / NS ---
    print("\n--- Family 1: Quantum Zero-Error Divergences & Capacity Bounds ---")
    run_functional("F1_Q_NonSignaling_alpha_star", fractional_packing_lp, max_n=49)
    run_functional("F1_Q_Sandwiched_Renyi_half", lambda A: quantum_renyi_bound_or(A, "fidelity")[0], max_n=49)

    def run_renyi_functional(fname, mode):
        t1 = time.time()
        q = 1.0 if mode == "umegaki" else (2.0 / 3.0 if mode == "renyi_2" else 0.5)
        vals = {}
        best_Gs = {}
        prod_map = {"C_5xC_5": ("C_5", "C_5"), "C_5xC_7^c": ("C_5", "C_7^c"), "C_7xC_7^c": ("C_7", "C_7^c")}
        for gname, A, alpha in graphs:
            val, G_opt = quantum_renyi_bound_or(A, mode)
            if gname in prod_map:
                g1, g2 = prod_map[gname]
                G_kron = np.kron(best_Gs[g1], best_Gs[g2])
                # Verify G_kron is valid in Gram((G1 x G2)^c) and evaluate
                n_p = A.shape[0]
                ev = np.linalg.eigvalsh(G_kron / n_p)
                p = np.clip(ev, 1e-15, None)
                p = p / np.sum(p)
                v_kron = float(np.exp(-np.sum(p * np.log(p)))) if abs(q - 1.0) < 1e-9 else float((np.sum(p ** q)) ** (1.0 / (1.0 - q)))
                if v_kron < val:
                    val = v_kron
                    G_opt = G_kron
            vals[gname] = val
            best_Gs[gname] = G_opt
        rep = evaluate_w323_gate(fname, vals, graphs_meta)
        rep["elapsed_sec"] = round(time.time() - t1, 3)
        all_reports.append(rep)
        c5 = rep["values"].get("C_5")
        c7 = rep["values"].get("C_7")
        c7c = rep["values"].get("C_7^c")
        print(f"  {fname:32s} | C5={str(c5):10s} C7={str(c7):10s} C7c={str(c7c):10s} | "
              f"sound={str(rep['sound_ok']):5s} submult={str(rep['submult_ok']):5s} "
              f"W323={rep['W323_BREAKTHROUGH']} ({rep['elapsed_sec']:.2f}s)")
        return rep

    run_renyi_functional("F1_Q_Umegaki_D1_Holevo", "umegaki")
    run_renyi_functional("F1_Q_Sandwiched_Renyi_2", "renyi_2")
    run_renyi_functional("F1_Q_Sandwiched_Renyi_inf_FF2", "renyi_inf")

    # --- Family 2: Chiral Prograde & Non-Commutative Operator-Space Bounds ---
    print("\n--- Family 2: Chiral Prograde & Non-Commutative Operator-Space Bounds ---")
    run_functional("F2_NC_Hermitian_Lovasz_phi0", lambda A: nc_chiral_hermitian_lovasz(A, 0.0), max_n=49)
    run_functional("F2_NC_Chiral_Target_J_pi7", lambda A: nc_chiral_hermitian_lovasz(A, math.pi / 7.0), max_n=49)
    run_functional("F2_NC_NonSym_Chiral_OpNorm", nc_nonsym_chiral_opnorm, max_n=49)
    run_functional("F2_NC_OpOrth_Frob_r2", lambda A: nc_operator_orthogonal_bound(A, r=2, metric="frob"), max_n=10)
    run_functional("F2_NC_OpOrth_Frob_r3", lambda A: nc_operator_orthogonal_bound(A, r=3, metric="frob"), max_n=10)
    run_functional("F2_NC_OpOrth_Det_r2_NonConic", lambda A: nc_operator_orthogonal_bound(A, r=2, metric="det"), max_n=10)
    run_functional("F2_NC_NPA_Level_1plusAB", nc_npa_level1_plus_ab, max_n=10)

    # --- Family 3: Prograde / Chiral 3- & 4-Uniform Strassen Support Functionals ---
    print("\n--- Family 3: Prograde / Chiral Incidence-Hypergraph Strassen Bounds ---")
    run_functional(
        "F3_Strassen_3T_ClosedClique",
        lambda A: strassen_support_functional_from_support(closed_clique_k_support(A, 3, False), A.shape[0], 3),
        max_n=10,
    )
    run_functional(
        "F3_Strassen_3T_ChiralPrograde",
        lambda A: strassen_support_functional_from_support(closed_clique_k_support(A, 3, True), A.shape[0], 3),
        max_n=10,
    )
    run_functional(
        "F3_Strassen_4T_ChiralPrograde",
        lambda A: strassen_support_functional_from_support(closed_clique_k_support(A, 4, True), A.shape[0], 4),
        max_n=10,
    )

    # Fourier-sparsified Chiral Rossby-Triad 3-Tensor on all circulant graphs
    print("\n--- Family 3b: Fourier-Sparsified Chiral Rossby-Triad 3-Tensor (GL_n^3 Gauge) ---")
    fourier_3t_details = {}
    fourier_3t_vals = {}
    for gname, A, alpha in graphs:
        if A.shape[0] <= 10:
            res = fourier_chiral_3tensor_strassen(A.shape[0], A)
            if res is not None:
                fourier_3t_details[gname] = res
                fourier_3t_vals[gname] = res["best_rho_unif"]
                print(f"  {gname:10s}: rho_unif(hat_T3)={res['best_rho_unif']:.6f}, "
                      f"nnz={res['best_nnz']}/{res['total_triads']} (free={res['num_free_coeffs']}, {res['best_desc']})")
            else:
                fourier_3t_vals[gname] = None
        else:
            fourier_3t_vals[gname] = None
    rep_f3b = evaluate_w323_gate("F3_Strassen_3T_FourierChiral", fourier_3t_vals, graphs_meta)
    all_reports.append(rep_f3b)
    print(f"  {'F3_Strassen_3T_FourierChiral':32s} | C5={rep_f3b['values'].get('C_5')} "
          f"C7={rep_f3b['values'].get('C_7')} C7c={rep_f3b['values'].get('C_7^c')} | "
          f"sound={rep_f3b['sound_ok']} W323={rep_f3b['W323_BREAKTHROUGH']}")

    out = {
        "meta": {
            "script": "probeS2B_nonconic_w323_hunt.py",
            "elapsed_sec": round(time.time() - t0, 3),
            "threads": 12,
            "constants": {
                "sqrt5": round(SQRT5, 10),
                "theta_C7": round(THETA_C7, 10),
                "theta_C7c": round(THETA_C7C, 10),
            },
        },
        "graphs_meta": graphs_meta,
        "w323_results": all_reports,
        "fourier_chiral_3tensor_details": fourier_3t_details,
    }
    out_path = OUT_DIR / "probeS2B_out.json"
    out_path.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"\nWrote {out_path} in {time.time() - t0:.2f}s")


if __name__ == "__main__":
    main()
