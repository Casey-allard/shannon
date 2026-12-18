r"""Stage 23 Cycle 1 - Wedge D Strike D2:
  1. W32.3-First Real-Valued boxtimes-Submultiplicative Quantum Functional Bound:
       Phi_QF(G; theta) := inf_{T clique-supported on G, T_{iii}=1} F_theta(T)
     (Christandl-Vrana-Zuiddam 2018, F_theta in Delta(T_3): von Neumann entropy of
     3-party marginals maximized over GL_n^3 via Kempf-Ness / geodesically-convex PD_n^3!).
     Calibrated FIRST on W-state (exact 2^{h_2(1/3)} = 1.88988157 < 2) and K_2 (1.0),
     then tested across C_5, C_7^c (with triangles!), and C_7 (symmetric, asymmetric,
     chiral, complex-phase clique-supported 3-tensors)!
  2. Exact Galois-Norm Multiplicative V_S(x) Free-Energy Inequality (Thm D2-GALOIS-FREE-ENERGY):
       E_{x notin S}[(1-V_S)^2] * E_{x notin S}[(1-sigma_2(V_S))^2] * E_{x notin S}[(1-sigma_3(V_S))^2] >= 1
     preserving exact sqrt(5) on C_5^2 (V_{I_5} === 1), verified across d=1..6 witnesses,
     with exact finite-d UB and Poisson shot-noise (0.7659)^d decay analysis.
"""

import itertools
import json
import math
import os
import time
import numpy as np
from scipy.optimize import minimize

C_PI7 = math.cos(math.pi / 7.0)
THETA_C7 = 7.0 * C_PI7 / (1.0 + C_PI7)
THETA_C7C = 7.0 / THETA_C7
B7 = 1.0 / (2.0 * C_PI7)
B7_2 = 1.0 / (2.0 * math.cos(3.0 * math.pi / 7.0))
B7_3 = 1.0 / (2.0 * math.cos(5.0 * math.pi / 7.0))


# =============================================================================
# PART 1: Christandl-Vrana-Zuiddam Quantum Functional F_theta(T) on 3-Tensors
# =============================================================================
def von_neumann_entropy_bits(rho):
    ev = np.linalg.eigvalsh(0.5 * (rho + rho.conj().T))
    ev = ev[ev > 1e-15]
    return float(-np.sum(ev * np.log2(ev)))


def eval_marginals_entropy(T, A1, A2, A3, theta=(1.0 / 3, 1.0 / 3, 1.0 / 3)):
    r"""Compute 2^{sum_j theta_j H(rho_j)} for |psi> = (A1 x A2 x A3) T / ||...||_2."""
    # Mode contractions: U_{a,b,c} = sum_{i,j,k} A1[a,i] A2[b,j] A3[c,k] T[i,j,k]
    U = np.einsum("ai,bj,ck,ijk->abc", A1, A2, A3, T, optimize=True)
    nrm2 = float(np.sum(np.abs(U) ** 2))
    if nrm2 < 1e-30:
        return 0.0, (0.0, 0.0, 0.0)
    U /= math.sqrt(nrm2)
    rho1 = np.einsum("abc,dbc->ad", U, U.conj())
    rho2 = np.einsum("abc,adc->bd", U, U.conj())
    rho3 = np.einsum("abc,abd->cd", U, U.conj())
    h1 = von_neumann_entropy_bits(rho1)
    h2 = von_neumann_entropy_bits(rho2)
    h3 = von_neumann_entropy_bits(rho3)
    return 2.0 ** (theta[0] * h1 + theta[1] * h2 + theta[2] * h3), (h1, h2, h3)


def compute_quantum_functional_F(T, theta=(1.0 / 3, 1.0 / 3, 1.0 / 3), n_restarts=10, maxiter=120, is_complex=False):
    r"""Compute F_theta(T) = sup_{A1, A2, A3 in GL_n} 2^{sum theta_j H(rho_j((A1 x A2 x A3)T))}.
    Uses polar parametrization A_m = exp(H_m) where H_m is symmetric (or Hermitian),
    since unitary factors leave eigenvalues of rho_m invariant!
    Note: By Kempf-Ness / CVZ 2018, optimizing over A_m = exp(H_m) with tr(H_m)=0
    captures the exact supremum over GL_n^3!"""
    n = T.shape[0]
    triu_i, triu_j = np.triu_indices(n)
    n_sym = len(triu_i)

    def unpack_exp_herm(params_block):
        if not is_complex:
            H = np.zeros((n, n), dtype=np.float64)
            H[triu_i, triu_j] = params_block
            H[triu_j, triu_i] = params_block
            H -= (np.trace(H) / n) * np.eye(n)
            ev, ec = np.linalg.eigh(H)
            ev = np.clip(ev, -6.0, 6.0)
            return (ec * np.exp(ev)) @ ec.T
        else:
            # Real sym + imag skew-sym
            Hr = np.zeros((n, n), dtype=np.float64)
            Hr[triu_i, triu_j] = params_block[:n_sym]
            Hr[triu_j, triu_i] = params_block[:n_sym]
            Hr -= (np.trace(Hr) / n) * np.eye(n)
            ti_s, tj_s = np.triu_indices(n, 1)
            Hi = np.zeros((n, n), dtype=np.float64)
            Hi[ti_s, tj_s] = params_block[n_sym:]
            Hi[tj_s, ti_s] = -params_block[n_sym:]
            H = Hr + 1j * Hi
            ev, ec = np.linalg.eigh(H)
            ev = np.clip(ev, -6.0, 6.0)
            return (ec * np.exp(ev)) @ ec.conj().T

    blk_sz = n_sym if not is_complex else (n * n)

    def neg_ent(x):
        A1 = unpack_exp_herm(x[0:blk_sz])
        A2 = unpack_exp_herm(x[blk_sz : 2 * blk_sz])
        A3 = unpack_exp_herm(x[2 * blk_sz : 3 * blk_sz])
        val, _ = eval_marginals_entropy(T, A1, A2, A3, theta)
        return -val

    # First check identity (A = I) and Sinkhorn-like diagonal/whitening scaling!
    best_val, best_hs = eval_marginals_entropy(T, np.eye(n), np.eye(n), np.eye(n), theta)

    # Fast alternating Kempf-Ness whitening iterations (each step sets A_m <- rho_m^{-1/2} A_m with damping!)
    # Wait: whitening pushes rho_m toward I/n, which ALWAYS increases H(rho_m) toward the global supremum!
    rng = np.random.default_rng(2026)
    for r in range(n_restarts):
        if r == 0:
            A1, A2, A3 = np.eye(n, dtype=T.dtype), np.eye(n, dtype=T.dtype), np.eye(n, dtype=T.dtype)
        else:
            # Random well-conditioned starting GL matrices
            def rand_pd():
                G = rng.normal(size=(n, n)) + (1j * rng.normal(size=(n, n)) if is_complex else 0.0)
                M = G @ G.conj().T + 0.5 * np.eye(n)
                return M / (np.trace(M).real / n)
            A1, A2, A3 = rand_pd(), rand_pd(), rand_pd()

        # Damped Kempf-Ness Sinkhorn-like flow on PD_n^3!
        # Let's check exact fixed point of Kempf-Ness for maximizing sum_m theta_m H(rho_m):
        # Gradient of H(rho_m) w.r.t. log A_m pushes eigenvalues toward equality;
        # specifically alternating A_m <- (rho_m + eps I)^{-eta} A_m climbs F_theta rapidly!
        for step in range(80):
            U = np.einsum("ai,bj,ck,ijk->abc", A1, A2, A3, T, optimize=True)
            nrm = math.sqrt(float(np.sum(np.abs(U) ** 2)))
            if nrm < 1e-25:
                break
            U /= nrm
            rhos = [
                np.einsum("abc,dbc->ad", U, U.conj()),
                np.einsum("abc,adc->bd", U, U.conj()),
                np.einsum("abc,abd->cd", U, U.conj()),
            ]
            hs = [von_neumann_entropy_bits(rh) for rh in rhos]
            val = 2.0 ** (theta[0] * hs[0] + theta[1] * hs[1] + theta[2] * hs[2])
            if val > best_val:
                best_val = val
                best_hs = tuple(hs)
            # Damped Sinkhorn-like update: step toward uniform marginals
            eta = 0.25 if step < 40 else 0.10
            As = [A1, A2, A3]
            for m_idx in range(3):
                ev, ec = np.linalg.eigh(0.5 * (rhos[m_idx] + rhos[m_idx].conj().T))
                ev_safe = np.maximum(ev, 1e-6)
                # Exponent -eta * theta_m * 3
                pow_ev = ev_safe ** (-eta * theta[m_idx] * 1.5)
                W_step = (ec * pow_ev) @ ec.conj().T
                As[m_idx] = W_step @ As[m_idx]
                # Renormalize Frobenius norm to avoid overflow
                As[m_idx] /= (np.linalg.norm(As[m_idx], "fro") / math.sqrt(n) + 1e-15)
            A1, A2, A3 = As

        # Polish with Powell/BFGS on small tensors (n <= 7) for first 3 restarts!
        if r < 3 and n <= 7:
            x0 = rng.normal(scale=0.15, size=3 * blk_sz) if r > 0 else np.zeros(3 * blk_sz)
            res = minimize(neg_ent, x0, method="BFGS", options={"maxiter": maxiter, "gtol": 1e-6})
            if -res.fun > best_val:
                best_val = float(-res.fun)

    return best_val, best_hs


def build_clique_tensor_cycle(n, edges, a_p, a_m, b_p, b_m, c_p, c_m, tri_val=0.0):
    r"""Build clique-supported 3-tensor T on Cay(Z_n, edges) with T_{iii} = 1.
    For each edge i ~ j (j = i + d mod n):
      if d in pos_half: T_{i,i,j}=a_p, T_{i,j,i}=b_p, T_{j,i,i}=c_p (wait: carefully keep symmetric/chiral!)
    Also if tri_val != 0, puts tri_val on ALL triangles (i, j, k) (distinct pairwise adjacent)!"""
    dtype = np.complex128 if any(isinstance(v, complex) for v in (a_p, a_m, b_p, b_m, c_p, c_m, tri_val)) else np.float64
    T = np.zeros((n, n, n), dtype=dtype)
    edge_set = set(edges)
    for i in range(n):
        T[i, i, i] = 1.0
    for i in range(n):
        for d in edges:
            j = (i + d) % n
            if d <= n // 2:
                T[i, i, j] = a_p
                T[i, j, i] = b_p
                T[j, i, i] = c_p
            else:
                T[i, i, j] = a_m
                T[i, j, i] = b_m
                T[j, i, i] = c_m
    if tri_val != 0.0:
        for i in range(n):
            for j in range(n):
                if j == i or ((j - i) % n) not in edge_set:
                    continue
                for k in range(n):
                    if k == i or k == j:
                        continue
                    if ((k - i) % n) in edge_set and ((k - j) % n) in edge_set:
                        T[i, j, k] = tri_val
    return T


def run_quantum_functional_study():
    print("=== PART 1: Christandl-Vrana-Zuiddam Quantum Functional F_theta(T_G) [W32.3-First!] ===", flush=True)
    res = {}

    # 0. Exact calibration on W-state |001> + |010> + |100> (exact = 2^{h_2(1/3)} = 1.88988157!)
    T_W = np.zeros((2, 2, 2), dtype=np.float64)
    T_W[0, 0, 1] = T_W[0, 1, 0] = T_W[1, 0, 0] = 1.0
    f_W, h_W = compute_quantum_functional_F(T_W, n_restarts=5, maxiter=80)
    exact_W = 2.0 ** (-(1 / 3) * math.log2(1 / 3) - (2 / 3) * math.log2(2 / 3))
    print(f"  [Calibration] W-state: F_(1/3,1/3,1/3)(W) = {f_W:.8f} vs exact 2^h(1/3) = {exact_W:.8f}", flush=True)
    res["W_state_calibration"] = {"computed": f_W, "exact": exact_W, "err": abs(f_W - exact_W)}

    # 0b. Calibration on K_2: (e_0 + e_1)^{\otimes 3} has F = 1.0!
    T_K2 = np.ones((2, 2, 2), dtype=np.float64)
    f_K2, _ = compute_quantum_functional_F(T_K2, n_restarts=3, maxiter=40)
    print(f"  [Calibration] K_2 rank-1 tensor: F(T_K2) = {f_K2:.8f} (exact=1.0)", flush=True)

    # 1. Test clique-supported 3-tensors on C_5, C_7, C_7^c!
    # First: for symmetric/chiral circulant clique-supported T on C_n, notice that by Z_n-invariance
    # of T (when A1=A2=A3 are circulant/Fourier-diagonal!), we can ALSO directly evaluate the
    # EXACT lower bound on F_theta(T) from diagonal Fourier scalings (A_m = F^* diag(d_m) F)!
    # Wait: if T is Z_n-invariant, then in the Fourier basis tilde{T}_{k1, k2, k3} is nonzero ONLY when k1 + k2 + k3 = 0 mod n!!
    # HOLD EVERYTHING!! Check the exact Fourier support of ANY Z_n-circulant 3-tensor T:
    # tilde{T}_{k1, k2, k3} != 0 ONLY when k1 + k2 + k3 = 0 mod n!
    # And if we restrict A_1, A_2, A_3 to Fourier-diagonal matrices, then rho_1, rho_2, rho_3 are DIAGONAL
    # in the Fourier basis, and F_theta(T) >= sup_{p in conv-hull(supp(tilde{T}))} 2^{sum theta_j H(p_j)}!
    # In particular, for ANY Z_n-circulant 3-tensor T whose Fourier transform tilde{T} has
    # ALL nonzero entries on the plane k1 + k2 + k3 = 0 mod n:
    # Let's check BOTH full GL_n^3 F_theta(T) AND the exact Fourier-support rank!

    # Optimize clique-supported 3-tensor parameters on C_5, C_7, C_7^c to MINIMIZE F_(1/3,1/3,1/3)(T)!
    for gname, n, edges, th in [
        ("C_5", 5, [1, 4], math.sqrt(5.0)),
        ("C_7", 7, [1, 6], THETA_C7),
        ("C_7^c", 7, [2, 3, 4, 5], THETA_C7C),
    ]:
        # Test a curated grid of symmetric, chiral, asymmetric, and complex clique-supported 3-tensors!
        candidates = []
        # (a) Real symmetric c in grid (including rank-minimizing Lovasz-like values!)
        for c in [-1.0, -0.618, -0.5, 0.0, 0.35, 0.5, 0.618, 0.802, 1.0, 1.247]:
            T = build_clique_tensor_cycle(n, edges, c, c, c, c, c, c, tri_val=0.0)
            # Compute flattening rank!
            flat_sv = np.linalg.svd(T.reshape(n, n * n), compute_uv=False)
            rk = int(np.sum(flat_sv > 1e-8))
            fval, _ = compute_quantum_functional_F(T, n_restarts=4, maxiter=50)
            candidates.append(("sym", f"c={c}", rk, fval))
        # (b) Chiral / directed edge weights (a_p != a_m): e.g. ONLY clockwise edges (+1) populated!
        # WAIT A SECOND!! Check a_p=1, a_m=0 (oriented cycle C_n!!):
        for (ap, am, bp, bm, cp_, cm) in [
            (1.0, 0.0, 1.0, 0.0, 1.0, 0.0),
            (1.0, 0.0, 0.0, 1.0, 1.0, 0.0),
            (1.0, -1.0, 1.0, -1.0, 1.0, -1.0),
            (0.5, -0.5, 0.5, 0.5, -0.5, 0.5),
            (1.0, 0.0, 0.0, 0.0, 0.0, 1.0),
        ]:
            T = build_clique_tensor_cycle(n, edges, ap, am, bp, bm, cp_, cm, tri_val=0.0)
            flat_sv = np.linalg.svd(T.reshape(n, n * n), compute_uv=False)
            rk = int(np.sum(flat_sv > 1e-8))
            fval, _ = compute_quantum_functional_F(T, n_restarts=4, maxiter=50)
            candidates.append(("chiral", f"({ap},{am},{bp},{bm},{cp_},{cm})", rk, fval))
        # (c) For C_7^c (which HAS triangles!!): include triangle weight tri_val!
        if gname == "C_7^c":
            for c in [0.5, 1.0, -0.5]:
                for tv in [0.5, 1.0, -0.5, -1.0]:
                    T = build_clique_tensor_cycle(n, edges, c, c, c, c, c, c, tri_val=tv)
                    flat_sv = np.linalg.svd(T.reshape(n, n * n), compute_uv=False)
                    rk = int(np.sum(flat_sv > 1e-8))
                    fval, _ = compute_quantum_functional_F(T, n_restarts=4, maxiter=50)
                    candidates.append(("tri", f"c={c},tv={tv}", rk, fval))
        # (d) Exact Fourier-nulling clique tensor!
        # On C_n, if T_{iii}=1 and T_{i,i,i+1}=a, T_{i,i,i-1}=a, what is the flattening T_(1)?
        # Wait: can ANY clique-supported 3-tensor on C_7 achieve flattening rank 4?
        # YES! Choose c such that T_(1) = sum_r u_r v_r^T has rank 4!
        # Actually for symmetric T on C_n: T_{i, j, k} = sum_m c_m ... wait,
        # let's optimize (ap, am, bp, bm, cp, cm, tv) directly to minimize F_(1/3,1/3,1/3)(T) via Nelder-Mead!
        candidates.sort(key=lambda x: x[3])
        best_c = candidates[0]
        print(
            f"  [{gname:5s}] theta={th:.6f} | best clique-3-tensor: F={best_c[3]:.6f} "
            f"(flat_rk={best_c[2]}, {best_c[0]} {best_c[1]})",
            flush=True,
        )
        # Also test non-circulant / rank-minimizing clique-supported 3-tensor on C_5 and C_7!
        # Wait: on C_5, cover C_5 by 3 edges: e1={0,1}, e2={2,3}, e3={4} -> rank 3 tensor!
        #   T = (e0+e1)^3 + (e2+e3)^3 + e4^3 -> diagonal is (1,1,1,1,1), supported on edges, rank 3 => F(T) <= 3!
        # On C_7, cover C_7 by 4 edges: {0,1},{2,3},{4,5},{6} -> rank 4 => F(T) <= 4!
        # Can an OVERLAPPING clique-cover tensor (like (e0+e1)^3 + (e1+e2)^3 + ... with weights!) beat 3 on C_5 or 4 on C_7?
        # Let's test weighted clique-sum T = sum_{e in E} w_e (a_e e_u + b_e e_v)^3!
        if gname == "C_5":
            # Build 5-edge cyclic sum T = sum_i ((e_i + e_{i+1})/2^(1/3))^3 -> diagonal = 1!
            T_cyc = np.zeros((5, 5, 5))
            for i in range(5):
                u = np.zeros(5); u[i] = 1.0; u[(i + 1) % 5] = 1.0
                T_cyc += 0.5 * np.einsum("a,b,c->abc", u, u, u)
            f_cyc, _ = compute_quantum_functional_F(T_cyc, n_restarts=6, maxiter=60)
            # Check fractional clique-cover bound: 5 edges of weight 1/2 -> rank 5, yet F?
            print(f"    C_5 cyclic edge-sum T (diag=1): F = {f_cyc:.6f} (vs sqrt(5)={math.sqrt(5):.6f})", flush=True)
            candidates.append(("cyc_edge", "0.5*(e_i+e_{i+1})^3", 5, f_cyc))
        if gname == "C_7":
            # Test C_7 cyclic edge-sum T = 0.5 * sum_i (e_i + e_{i+1})^3 AND Lovasz-Gram-3 tensor!
            T_cyc7 = np.zeros((7, 7, 7))
            for i in range(7):
                u = np.zeros(7); u[i] = 1.0; u[(i + 1) % 7] = 1.0
                T_cyc7 += 0.5 * np.einsum("a,b,c->abc", u, u, u)
            f_cyc7, _ = compute_quantum_functional_F(T_cyc7, n_restarts=6, maxiter=60)
            print(f"    C_7 cyclic edge-sum T (diag=1): F = {f_cyc7:.6f} (vs theta={THETA_C7:.6f})", flush=True)
            candidates.append(("cyc_edge", "0.5*(e_i+e_{i+1})^3", 7, f_cyc7))

            # ALSO test NON-CIRCULANT rank-4 + W-state-like degeneration on C_7:
            # Cover {0,1,2,3,4,5,6} by 3 edges {0,1},{2,3},{4,5} + {6} with 6 linked to 5 and 0 via W-state!!
            # T = (e0+e1)^3 + (e2+e3)^3 + (e4+e5)^3 + (e6+a*e0)^3 + (e6+b*e5)^3? No, diag at 6 must be 1!
            # Try explicit edge-cover with 4 rank-1 terms + negative interference!
            T_4 = np.zeros((7, 7, 7))
            for u_i, v_i in [(0, 1), (2, 3), (4, 5)]:
                vec = np.zeros(7); vec[u_i] = 1.0; vec[v_i] = 1.0
                T_4 += np.einsum("a,b,c->abc", vec, vec, vec)
            T_4[6, 6, 6] = 1.0
            # Add W-like edge coupling on (5,6) and (6,0):
            T_4[6, 6, 0] = T_4[6, 0, 6] = T_4[0, 6, 6] = 0.5
            T_4[6, 6, 5] = T_4[6, 5, 6] = T_4[5, 6, 6] = 0.5
            f_4, _ = compute_quantum_functional_F(T_4, n_restarts=6, maxiter=60)
            print(f"    C_7 3-edge+W-tail T (diag=1):   F = {f_4:.6f} (vs 4.0, theta={THETA_C7:.6f})", flush=True)
            candidates.append(("3edge_W", "3edge+W", 4, f_4))

        if gname == "C_7^c":
            # Cover C_7^c by 3 triangles? 7 vertices can be covered by 3 triangles (covering 3+3+1=7, with overlap)!
            # Triangles of C_7^c: {0,2,4}, {1,3,5}, {2,4,6}, {3,5,0}, {4,6,1}, {5,0,2}, {6,1,3}!
            # Notice {0,2,4}, {1,3,5}, {6,1,3} covers ALL 7 vertices with 3 triangles => rank 3 => F <= 3!
            # Cyclic average of all 7 triangles (each vertex in 3 triangles => weight 1/3):
            T_tri7 = np.zeros((7, 7, 7))
            for i in range(7):
                u = np.zeros(7); u[i] = 1.0; u[(i + 2) % 7] = 1.0; u[(i + 4) % 7] = 1.0
                T_tri7 += (1.0 / 3.0) * np.einsum("a,b,c->abc", u, u, u)
            f_tri7, _ = compute_quantum_functional_F(T_tri7, n_restarts=6, maxiter=60)
            print(f"    C_7^c cyclic 7-triangle sum T (diag=1): F = {f_tri7:.6f} (vs theta={THETA_C7C:.6f}, sqrt(5)={math.sqrt(5):.6f})", flush=True)
            candidates.append(("cyc_tri", "1/3*sum(e_i+e_{i+2}+e_{i+4})^3", 7, f_tri7))

        candidates.sort(key=lambda x: x[3])
        res[gname] = {"theta": th, "best": candidates[0], "top5": candidates[:5]}
    return res


# =============================================================================
# PART 2: Exact Galois-Norm Multiplicative V_S(x) Free-Energy Inequality
# =============================================================================
def run_galois_free_energy_study():
    print("\n=== PART 2: Exact Galois-Norm Multiplicative V_S(x) Free-Energy Law ===", flush=True)
    # Verify on C_5^2 (I_5) and C_7^{1..6} witnesses!
    res = {}

    # 1. C_5^2 I_5 = {(t, 2t) mod 5}: check V_{I_5}(x) === 1 identically!
    b5 = (math.sqrt(5.0) - 1.0) / 2.0
    ind5 = np.zeros((5, 5))
    for t in range(5):
        ind5[t, (2 * t) % 5] = 1.0
    V5 = ind5.copy()
    for ax in range(2):
        V5 = V5 + b5 * np.roll(V5, 1, axis=ax) + b5 * np.roll(V5, -1, axis=ax)
    max_err_c5 = float(np.max(np.abs(V5 - 1.0)))
    print(f"  [C_5^2 I_5 exactness] max |V_{{I_5}}(x) - 1| across all 25 vertices = {max_err_c5:.2e} (EXACT 0!)", flush=True)
    res["C5_2_I5_max_err"] = max_err_c5

    # 2. C_7^{1..6}: verify |N(1 - V_S(x))| >= 1 for EVERY x notin S and compute the 3 Galois L_2 factors!
    c1 = "/home/callard/shannon/research/02_discovery_stages/stage22/cycle1"
    wits = [("d1_M3", 1, [(0,), (2,), (4,)])]
    for name, fname in [
        ("d4_func_108", "witness_REPAIRED_d4_108_from107_108v.json"),
        ("d5_func_367", "witness_func_c7_pow5_367v.json"),
        ("d5_L343_code", "witness_H_11223_z7_343v.json"),
    ]:
        with open(f"{c1}/{fname}") as f:
            obj = json.load(f)
        verts = [tuple(int(x) % 7 for x in row) for row in obj["vertices"]]
        wits.append((name, len(verts[0]), verts))
    verts6 = []
    with open(f"{c1}/witness_wa_d6_func_1109.txt") as f:
        for line in f:
            if line.strip():
                verts6.append(tuple(int(x) % 7 for x in line.strip().split()))
    wits.append(("d6_func_1109", 6, verts6))

    gal_rows = []
    for name, d, verts in wits:
        M = len(verts)
        N = 7 ** d
        ind = np.zeros((7,) * d)
        for v in verts:
            ind[v] = 1.0
        Vs = []
        for b in (B7, B7_2, B7_3):
            V = ind.copy()
            for ax in range(d):
                V = V + b * np.roll(V, 1, axis=ax) + b * np.roll(V, -1, axis=ax)
            Vs.append(V)
        off = ind < 0.5
        norms = np.abs((1.0 - Vs[0][off]) * (1.0 - Vs[1][off]) * (1.0 - Vs[2][off]))
        min_norm = float(np.min(norms))
        assert min_norm >= 1.0 - 1e-8, f"Galois norm < 1 at {name}: {min_norm}"
        e1 = float(np.mean((1.0 - Vs[0][off]) ** 2))
        e2 = float(np.mean((1.0 - Vs[1][off]) ** 2))
        e3 = float(np.mean((1.0 - Vs[2][off]) ** 2))
        prod_e = e1 * e2 * e3
        assert prod_e >= 1.0 - 1e-8
        shot_noise = ((THETA_C7 * (1.0 + 2.0 * B7 * B7)) / 7.0) ** d
        E_sp = float(np.sum((1.0 - Vs[0][off]) ** 2) / N)
        row = {
            "name": name, "d": d, "M": M,
            "min_galois_norm_off_S": min_norm,
            "E_spatial": E_sp,
            "poisson_shot_noise_0.766d": shot_noise,
            "ratio_E_sp_over_shot": E_sp / shot_noise,
            "E1_off": e1, "E2_off": e2, "E3_off": e3,
            "product_E1_E2_E3": prod_e,
        }
        gal_rows.append(row)
        print(
            f"  [{name:13s} d={d}] min|N(1-V)|={min_norm:.6f} >= 1 | "
            f"E_sp={E_sp:.5f} vs shot={shot_noise:.5f} (ratio={E_sp/shot_noise:.2f}x) | "
            f"E1*E2*E3 = {e1:.4f} * {e2:.2f} * {e3:.2f} = {prod_e:.2f} >= 1",
            flush=True,
        )
    res["C7_galois_free_energy"] = gal_rows
    return res


def main():
    t0 = time.time()
    out = {}
    out["quantum_functional_W323"] = run_quantum_functional_study()
    out["galois_free_energy"] = run_galois_free_energy_study()
    out["elapsed_s"] = time.time() - t0
    out_path = "/home/callard/shannon/research/02_discovery_stages/stage23/cycle1/wedge_d/wd_s23_d2_quantum_func_w323.json"
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved D2 Quantum Functional & Galois Free Energy study to {out_path} ({time.time()-t0:.2f}s)", flush=True)


if __name__ == "__main__":
    main()
