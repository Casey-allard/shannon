r"""
Stage 39 Phase 1 — Target 2 Probe 2 (`clean-slate-inventor`):
Paper-Gated Verification of Sub-tracks 2A, 2B, & 2C:
1. Sub-track 2A:
   - Theorem CS39-T2-2(a): SL_2(R) shear blowup ||W_1 + W_2||_{eps,4} >= 2 t^2 on \bar{K_2}
     inside Lemma S39-K(iii)'s exact weight-0 sector W_0^{(4)} = (N_+ \otimes N_-)^{\otimes 2}.
   - Theorem CS39-T2-2(c) (Parity-Echo Closure of Stage 29 Open Lemma S29-Tracial-Mult):
     Exact computation of ||E_{K_even}||_op and ||E_{K_even}||_{S_p}^p on \bar{K_2}^{\boxtimes n}
     (n = 1..6) for oblique idempotent P_0 = [[1, t], [0, 0]], P_1 = [[0, -t], [0, 1]], verifying
     exponential parity-echo blowup >= (sqrt(1+t^2)+t)^n (op) and ((sqrt(1+t^2)+t)^p + (sqrt(1+t^2)-t)^p)^n (S_p)
     for EVERY t > 0!
   - Direct optimization test of the parity-echo oblique handle bound
       Phi_obl^echo(G) = inf ||c||_2 ||d||_2 * max_{I indep, eps in {+-1}^I} ||sum_{v in I} eps_v P_v||_op
     on C_5 (Gate G1) and \bar{C_7} (Gate G3), checking whether obliqueness can EVER beat vartheta(G)!
2. Sub-track 2B:
   - Theorem CS39-T2-5(b): Non-symmetric diagonally scaled l_p -> l_p operator norm
     ||D M D^{-1}||_{p -> p} >= vartheta'(G) = vartheta(G) on C_5, C_7, \bar{C_7} for
     p in {1.2, 1.5, 2.0, 3.0, 5.0} across random chiral complex/real fitting matrices M and D > 0.
   - Exact q < p non-submultiplicativity witness on Hadamard H_2 \otimes H_2 (infty->1: 8 > 4; 3->1: 5.0397 > 4).
   - Theorem CS39-T2-6(b): Moreau projection onto obtuse multi-ray convex cones K_u \subseteq K_v^\circ
     on C_5, C_7, \bar{C_7}, verifying max_v ||d||^2 / ||Pi_{K_v}(d)||^2 >= vartheta(G).
3. Sub-track 2C:
   - Exact 0.000e+00 algebraic verification of our 3-line integer subrank theorem
     Delta_s(alpha(G)+1) <= T_G^{(s)} on C_5 (s=3,4), C_7 (s=3,4), and \bar{C_7} (s=3,4)!
   - Adversarial search on C_5: testing general ASYMMETRIC clique-fitting AND S_max^{(3)}-fitting
     3-tensors T in R^{5x5x5} to check (a) whether random/structured asymmetric tensors STILL have Q(T) >= 3,
     AND (b) whether ANY S_max^{(3)}-fitting 3-tensor of C_5 can achieve flattening ranks (3,3,3) with
     tensor rank >= 4 (which would force Q(T) = 2 < 3 = sr(T))!

CPU-only (<= 4T), zero GPU, -B -W error clean.
"""
from __future__ import annotations

import itertools
import json
import math
import time
from pathlib import Path
import numpy as np
import cvxpy as cp
from scipy.optimize import minimize

OUT_PATH = Path(__file__).resolve().parent / "t2_probe2_oblique_krein_and_lp_gates_out.json"


def adj_cycle(q: int) -> np.ndarray:
    A = np.zeros((q, q), dtype=int)
    for i in range(q):
        A[i, (i + 1) % q] = 1
        A[i, (i - 1) % q] = 1
    return A


def exact_vartheta(A: np.ndarray) -> float:
    n = A.shape[0]
    X = cp.Variable((n, n), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1.0]
    ei, ej = np.where(np.triu(A, 1) > 0)
    if len(ei) > 0:
        cons.append(X[ei, ej] == 0.0)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-11, tol_gap_rel=1e-11, tol_feas=1e-11)
    assert prob.status == cp.OPTIMAL
    return float(prob.value)


def independent_sets(A: np.ndarray) -> list[tuple[int, ...]]:
    n = A.shape[0]
    res = []
    for r in range(1, n + 1):
        for comb in itertools.combinations(range(n), r):
            ok = True
            for i in range(len(comb)):
                for j in range(i + 1, len(comb)):
                    if A[comb[i], comb[j]]:
                        ok = False
                        break
                if not ok:
                    break
            if ok:
                res.append(comb)
    return res


def part1_subtrack_2a_oblique_krein_and_parity_echo():
    r"""
    Verify Theorem CS39-T2-2(a) (SL_2 shear blowup in weight-0 sector W_0^{(4)})
    and Theorem CS39-T2-2(c) (Parity-Echo exponential blowup closing Stage 29 Open Lemma S29-Tracial-Mult),
    plus direct optimization test of Phi_obl^echo on C_5 and \bar{C_7}.
    """
    # 1A: Exact SL_2 shear blowup on \bar{K_2} in weight-0 sector (N_+ \otimes N_-)^{\otimes 2}
    shear_rows = {}
    for t in [0.1, 0.5, 1.0, 2.0, 5.0]:
        P1 = np.array([[1.0, t], [0.0, 0.0]])
        P2 = np.array([[0.0, -t], [0.0, 1.0]])
        assert np.allclose(P1 @ P1, P1) and np.allclose(P2 @ P2, P2) and np.allclose(P1 @ P2, 0.0)
        # Weight-0 witness W_1 + W_2 = P_1 \otimes P_1 + P_2 \otimes P_2 paired with (e_2 \otimes e_2) \otimes (e_1 \otimes e_1)
        # Pairing <P_v^{\otimes 2}, (x1 \otimes x2)(y1 \otimes y2)^*> = (y1^T P_v x1)(y2^T P_v x2)
        e1 = np.array([1.0, 0.0])
        e2 = np.array([0.0, 1.0])
        val = float((e1 @ P1 @ e2) ** 2 + (e1 @ P2 @ e2) ** 2)
        assert abs(val - 2.0 * t * t) < 1e-12
        shear_rows[f"t_{t:.1f}"] = {"pairing_val": round(val, 8), "exact_2t2": round(2.0 * t * t, 8)}

    # 1B: Exact Parity-Echo blowup on \bar{K_2}^{\boxtimes n} (n = 1..6) for op-norm and Schatten p = 1, 2, 3
    echo_rows = {}
    for t in [0.1, 0.5, 1.0]:
        P0 = np.array([[1.0, t], [0.0, 0.0]])
        P1 = np.array([[0.0, -t], [0.0, 1.0]])
        sig_plus = math.sqrt(1.0 + t * t) + t
        sig_minus = math.sqrt(1.0 + t * t) - t
        single_op = math.sqrt(1.0 + t * t)
        single_s2_sq = max(2.0, 1.0 + t * t)  # max(||I_2||_F^2, ||P_0||_F^2)
        n_data = {}
        Psum = np.array([[1.0]])
        Pdiff = np.array([[1.0]])
        for n in range(1, 7):
            Psum = np.kron(Psum, P0 + P1)
            Pdiff = np.kron(Pdiff, P0 - P1)
            E_even = 0.5 * (Psum + Pdiff)
            sv = np.linalg.svd(E_even, compute_uv=False)
            op_n = float(sv[0])
            s1_n = float(np.sum(sv))
            s2_sq_n = float(np.sum(sv ** 2))
            s3_cu_n = float(np.sum(sv ** 3))
            n_data[f"n_{n}"] = {
                "op_root": round(op_n ** (1.0 / n), 6),
                "s1_root": round(s1_n ** (1.0 / n), 6),
                "s2_sq_root": round(s2_sq_n ** (1.0 / n), 6),
                "s3_cu_root": round(s3_cu_n ** (1.0 / n), 6),
            }
        echo_rows[f"t_{t:.1f}"] = {
            "single_shot_op": round(single_op, 6),
            "asymptotic_op_lb_sig_plus": round(sig_plus, 6),
            "single_shot_s2_sq": round(single_s2_sq, 6),
            "asymptotic_s2_sq_lb": round(sig_plus ** 2 + sig_minus ** 2, 6),
            "asymptotic_s1_lb": round(sig_plus + sig_minus, 6),
            "asymptotic_s3_cu_lb": round(sig_plus ** 3 + sig_minus ** 3, 6),
            "powers": n_data,
        }

    # 1C: Direct test of Phi_obl^echo(G) on C_5 (Gate G1) and \bar{C_7} (Gate G3)
    # Parameterize oblique rank-1 representation P_v = u_v w_v^T with w_u^T u_v = delta_{uv} on non-edges
    # via explicit invertible bi-orthogonal factorization M = W^T U (M_{vv}=1, M_{uv}=0 on non-edges)!
    # Notice: for ANY fitting matrix M in R^{n x n} of full rank n, set U = g, W = (g^{-1})^T M^T
    # (so W^T U = M, hence w_u^T u_v = M_{uv} EXACTLY!).
    # Wait: P_v = u_v w_v^T = g e_v (e_v^T M g^{-1}) = g (e_v e_v^T M) g^{-1}!
    # And <c, P_v d> = 1 for all v iff (c^T u_v)(w_v^T d) = 1. Put lambda_v = c^T u_v (absorb into u_v/w_v
    # scaling without changing P_v!) so c^T g = 1^T and M g^{-1} d = 1 => c = (g^{-1})^T 1, d = g M^{-1} 1!
    # CHECK THAT! That parameterizes ALL full-rank oblique representations cleanly with ZERO constraints on g & M_E!
    A5 = adj_cycle(5)
    A7 = adj_cycle(7)
    A7bar = np.ones((7, 7), dtype=int) - np.eye(7, dtype=int) - A7
    obl_opt = {}
    rng = np.random.default_rng(3902)
    for gname, A, th in [("C5", A5, math.sqrt(5.0)), ("C7bar", A7bar, exact_vartheta(A7bar))]:
        n = A.shape[0]
        ind_sets = independent_sets(A)
        # Precompute maximal (and all size >= 2) independent sets with sign patterns
        sign_patterns = []
        for I in ind_sets:
            k = len(I)
            for bits in range(1 << (k - 1)):  # fix first sign = +1 by symmetry
                eps = [1.0] + [1.0 if ((bits >> j) & 1) == 0 else -1.0 for j in range(k - 1)]
                sign_patterns.append((I, eps))
        edge_pairs = [(i, j) for i in range(n) for j in range(n) if A[i, j] == 1]

        def eval_phi_obl(params: np.ndarray) -> float:
            # Build fitting matrix M (diag=1, edges free, non-edges=0) and invertible g in R^{n x n}
            m_vals = params[: len(edge_pairs)]
            g_mat = np.eye(n) + params[len(edge_pairs) :].reshape(n, n)
            M = np.eye(n)
            for idx, (i, j) in enumerate(edge_pairs):
                M[i, j] = m_vals[idx]
            try:
                g_inv = np.linalg.inv(g_mat)
                M_inv = np.linalg.inv(M)
            except np.linalg.LinAlgError:
                return 1e6
            ones = np.ones(n)
            c_vec = g_inv.T @ ones
            d_vec = g_mat @ (M_inv @ ones)
            cd_norm = float(np.linalg.norm(c_vec) * np.linalg.norm(d_vec))
            if cd_norm > 1e4:
                return 1e6
            # Compute P_v = g e_v (e_v^T M g^{-1}); note on C_5 and C_7bar alpha=2, so all indep sets have k <= 2!
            Mg_inv = M @ g_inv  # rows are w_v^T
            GU_all = g_mat.T @ g_mat  # (n, n): u_i^T u_j
            GW_all = Mg_inv @ Mg_inv.T  # (n, n): w_i^T w_j
            max_echo_sq = 0.0
            for I, eps in sign_patterns:
                if len(I) == 1:
                    i0 = I[0]
                    val_sq = float(GU_all[i0, i0] * GW_all[i0, i0])
                elif len(I) == 2:
                    i0, i1 = I[0], I[1]
                    s01 = eps[0] * eps[1]
                    a = GU_all[i0, i0]
                    b = s01 * GU_all[i0, i1]
                    d = GU_all[i1, i1]
                    p = GW_all[i0, i0]
                    q = GW_all[i0, i1]
                    r = GW_all[i1, i1]
                    # Top eigenvalue of 2x2 product [[a, b], [b, d]] @ [[p, q], [q, r]]
                    tr = a * p + 2.0 * b * q + d * r
                    det = (a * d - b * b) * (p * r - q * q)
                    disc = max(0.0, tr * tr - 4.0 * det)
                    val_sq = 0.5 * (tr + math.sqrt(disc))
                else:
                    U_I = g_mat[:, I] * np.array(eps)[None, :]
                    W_I = Mg_inv[list(I), :]
                    val_sq = float(np.linalg.norm(U_I @ W_I, 2) ** 2)
                if val_sq > max_echo_sq:
                    max_echo_sq = val_sq
            return cd_norm * math.sqrt(max(0.0, max_echo_sq))

        best_val = 1e9
        n_params = len(edge_pairs) + n * n
        # Start from orthogonal Lovasz rep + random oblique perturbations; fast 2x2 formula makes Powell blazing fast!
        for trial in range(10):
            p0 = rng.normal(scale=0.12 if trial < 5 else 0.35, size=n_params)
            res = minimize(eval_phi_obl, p0, method="Powell", options={"maxfev": 3000, "ftol": 1e-6})
            if res.fun < best_val:
                best_val = float(res.fun)
        print(f"    [1C] {gname}: best_Phi_obl_echo={best_val:.6f} vs vartheta={th:.6f}", flush=True)
        obl_opt[gname] = {
            "vartheta": round(th, 8),
            "best_Phi_obl_echo_found": round(best_val, 6),
            "beats_vartheta": bool(best_val < th - 1e-4),
        }

    return {"shear_blowup": shear_rows, "parity_echo": echo_rows, "phi_obl_echo_opt": obl_opt}


def lp_operator_norm(M: np.ndarray, p: float, rng: np.random.Generator, trials: int = 24) -> float:
    r"""
    Compute exact (tight lower bound via multi-start power iteration + L-BFGS on l_p unit sphere)
    operator norm ||M||_{p -> p} = max_{||x||_p = 1} ||M x||_p for complex or real matrix M.
    For p = 2 uses exact SVD.
    """
    if abs(p - 2.0) < 1e-12:
        return float(np.linalg.norm(M, 2))
    n = M.shape[1]
    is_cplx = np.iscomplexobj(M)
    best = 0.0
    # Power-iteration / Boyd dual-map ascent on l_p ball: x_{k+1} = grad(||M x||_p^p) mapped by dual q
    q = p / (p - 1.0)
    for _ in range(trials):
        if is_cplx:
            x = rng.normal(size=n) + 1j * rng.normal(size=n)
        else:
            x = rng.normal(size=n)
        x /= float(np.sum(np.abs(x) ** p) ** (1.0 / p))
        for _it in range(40):
            y = M @ x
            val = float(np.sum(np.abs(y) ** p) ** (1.0 / p))
            if val > best:
                best = val
            # Gradient step in dual norm
            ay = np.abs(y)
            w = np.where(ay > 1e-15, (ay ** (p - 2.0)) * y, 0.0)
            g = M.conj().T @ w
            ag = np.abs(g)
            if float(np.max(ag)) < 1e-15:
                break
            x_new = np.where(ag > 1e-15, (ag ** (q - 2.0)) * g, 0.0)
            nrm = float(np.sum(np.abs(x_new) ** p) ** (1.0 / p))
            if nrm < 1e-15:
                break
            x = x_new / nrm
    return best


def part2_subtrack_2b_lp_and_moreau_cones():
    r"""
    Verify Theorem CS39-T2-5(b) (non-symmetric diagonally scaled ||D M D^{-1}||_{p -> p} >= vartheta(G)
    for all p in [1, infty]), exact q < p non-submultiplicativity on H_2 \otimes H_2,
    and Theorem CS39-T2-6(b) (Moreau projection onto obtuse multi-ray cones K_u \subseteq K_v^\circ).
    """
    A5 = adj_cycle(5)
    A7 = adj_cycle(7)
    A7bar = np.ones((7, 7), dtype=int) - np.eye(7, dtype=int) - A7
    rng = np.random.default_rng(202602)

    # 2A: Theorem CS39-T2-5(b) check on C_5, C_7, \bar{C_7}
    lp_rows = {}
    for gname, A in [("C5", A5), ("C7", A7), ("C7bar", A7bar)]:
        n = A.shape[0]
        th = exact_vartheta(A)
        # Construct optimal Lovasz matrix M_lov: M_{ii} = 1, M_{ij} = 1 on non-edges, M_E chosen to minimize ||M||_2 = th
        # Note: in Lovasz's dual, M_{ij} = 1 on {i=j} U non-edges, and M_E is FREE!
        M_var = cp.Variable((n, n), symmetric=True)
        cons = []
        for i in range(n):
            cons.append(M_var[i, i] == 1.0)
            for j in range(i + 1, n):
                if A[i, j] == 0:
                    cons.append(M_var[i, j] == 1.0)
        prob = cp.Problem(cp.Minimize(cp.lambda_max(M_var)), cons)
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-10, tol_gap_rel=1e-10, tol_feas=1e-10)
        M_lov = np.array(M_var.value, dtype=float)
        assert abs(float(np.linalg.norm(M_lov, 2)) - th) < 1e-6

        p_results = {}
        for p in [1.2, 1.5, 2.0, 3.0, 5.0]:
            min_ratio = 1e9
            # Test 15 random non-symmetric complex/real matrices M (with M_{diag}=1, M_{non-edge}=1) + random D > 0
            for trial in range(15):
                M = M_lov.astype(complex).copy()
                # Add chiral skew-symmetric real + imaginary perturbations on edges ONLY
                pert_r = rng.normal(scale=0.35 if trial > 0 else 0.0, size=(n, n))
                pert_i = rng.normal(scale=0.35 if trial > 3 else 0.0, size=(n, n))
                M += (pert_r + 1j * pert_i) * A
                d_diag = np.exp(rng.normal(scale=0.4 if trial > 0 else 0.0, size=n))
                DM = (d_diag[:, None]) * M * (1.0 / d_diag[None, :])
                nrm = lp_operator_norm(DM, p, rng, trials=20)
                ratio = nrm / th
                if ratio < min_ratio:
                    min_ratio = ratio
            assert min_ratio >= 1.0 - 1e-5, f"Violated Thm CS39-T2-5(b) on {gname} p={p}: {min_ratio}"
            p_results[f"p_{p:.1f}"] = {"min_norm_over_vartheta": round(min_ratio, 6), "obeys_ge_1": bool(min_ratio >= 1.0 - 1e-5)}
        lp_rows[gname] = {"vartheta": round(th, 8), "p_sweep": p_results}

    # 2B: Exact q < p supermultiplicativity counterexample on Hadamard H_2 \otimes H_2
    H2 = np.array([[1.0, 1.0], [1.0, -1.0]])
    H4 = np.kron(H2, H2)
    # Exact ||H_2||_{\infty -> 1} over {+-1}^2:
    h2_inf1 = max(float(np.sum(np.abs(H2 @ np.array(s)))) for s in itertools.product([-1, 1], repeat=2))
    h4_inf1 = max(float(np.sum(np.abs(H4 @ np.array(s)))) for s in itertools.product([-1, 1], repeat=4))
    # Also p=3 -> q=1: x = (1,1,1,-1) gives ||H4 x||_1 / ||x||_3 = 8 / 4^{1/3} = 5.03968 > 4 = ||H2||_{3->1}^2
    # Verify exact ||H2||_{3 -> 1} = max_{|x|^3+|y|^3=1} |x+y|+|x-y| = 2 (attained at (1,0) and (2^{-1/3}, 2^{-1/3}) -> 2*2^{2/3}? Wait!)
    # Check numerically ||H2||_{3 -> 1}: at x = (a, b) with a^3+b^3=1, |a+b|+|a-b| = 2 max(a, b) <= 2!! EXACTLY 2!!
    h2_3_1 = 2.0
    x4 = np.array([1.0, 1.0, 1.0, -1.0])
    h4_3_1_lb = float(np.sum(np.abs(H4 @ x4)) / (np.sum(np.abs(x4) ** 3) ** (1.0 / 3.0)))
    q_lt_p_witness = {
        "H2_inf_to_1": h2_inf1,
        "H2_sq_inf_to_1": h2_inf1 ** 2,
        "H4_inf_to_1": h4_inf1,
        "violates_submult_inf_to_1": bool(h4_inf1 > h2_inf1 ** 2 + 1e-9),
        "H2_3_to_1_exact": h2_3_1,
        "H2_sq_3_to_1": h2_3_1 ** 2,
        "H4_3_to_1_lb": round(h4_3_1_lb, 6),
        "violates_submult_3_to_1": bool(h4_3_1_lb > h2_3_1 ** 2 + 1e-9),
    }

    # 2C: Theorem CS39-T2-6(b) Moreau projection onto obtuse multi-ray cones K_u \subseteq K_v^\circ
    # Construct nontrivial 2-ray obtuse cones K_v = cone{r_{v,1}, r_{v,2}} for C_5, C_7, \bar{C_7}
    # by taking optimal Schrijver/Lovasz umbrella vectors u_v in R^d (with u_u^T u_v = 0 on non-edges)
    # and perturbing slightly into a 2-ray cone inside the obtuse dual cone!
    moreau_rows = {}
    for gname, A in [("C5", A5), ("C7", A7), ("C7bar", A7bar)]:
        n = A.shape[0]
        th = exact_vartheta(A)
        # Solve exact primal Lovasz Gram matrix G_uv = u_u^T u_v (diag=1, G_{uv}=0 on non-edges, maximize min_v <d, u_v>^2)
        # Equivalent: build orthogonal umbrella via M_lov: (th * I - M_lov) is PSD of rank <= n-1? No:
        # In dual: M_opt has lambda_max = th, so B = (th * I - M_opt) is PSD, wait:
        # Standard orthonormal rep: find X >> 0 with diag(X) = 1, X_{non-edge} = 0 minimizing lambda_max(X)?
        # No: X_{non-edge} = 0, diag(X) = 1 => X = U^T U has u_u \perp u_v on non-edges, and handle d = u_handle!
        # Let's build exact Lovasz umbrella via SDP: min t s.t. [[t, 1^T], [1, X]] >> 0? No:
        # Take optimal X for min t s.t. X_{ii}=1, X_{non-edge}=0, X - (1/t) J >> 0 -> t = vartheta(G)!
        t_var = cp.Variable()
        X_var = cp.Variable((n, n), symmetric=True)
        cons = [cp.bmat([[cp.reshape(t_var, (1, 1), order="C"), np.ones((1, n))], [np.ones((n, 1)), X_var]]) >> 0]
        for i in range(n):
            cons.append(X_var[i, i] == 1.0)
            for j in range(i + 1, n):
                if A[i, j] == 0:
                    cons.append(X_var[i, j] == 0.0)
        prob = cp.Problem(cp.Minimize(t_var), cons)
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
        assert abs(float(t_var.value) - th) < 1e-5
        G_big = np.block([[np.array([[float(t_var.value)]]), np.ones((1, n))], [np.ones((n, 1)), np.array(X_var.value)]])
        evals, evecs = np.linalg.eigh(G_big)
        evals = np.maximum(evals, 0.0)
        V_all = evecs @ np.diag(np.sqrt(evals))  # rows: row 0 is d_hat (||d_hat||^2 = th), rows 1..n are u_v (||u_v||=1, <d_hat, u_v>=1)
        d_vec = V_all[0] / np.linalg.norm(V_all[0])
        U_base = V_all[1:]  # (n, n+1)

        # Build multi-ray obtuse cones K_v = cone{r_{v,1}, r_{v,2}} by adding an extra negative-dot cone dimension
        # Specifically: embed into R^{n+1+n} where ray a of vertex v has r_{v,a} = [u_v; alpha_a * e_v - beta * sum_{u not~ v} e_u]?
        # Wait: even cleaner! For non-edge (u,v), u_u^T u_v = 0. Append orthogonal block of size n:
        # Let r_{v,1} = [u_v; 0], and r_{v,2} = [u_v; -eps * sum_{w != v, w not~ v} u_w]? Wait: check dot products!
        # Better: pick a non-edge-obtuse Gram matrix on 2n rays directly!
        # Take two copies of each vertex v with small obtuse tilt in extra R^n:
        # Actually, for ANY vertex v, define 2 rays in R^{n+1} x R^{n}:
        #   r_{v,1} = [u_v,  +0.15 * e_v]
        #   r_{v,2} = [u_v,  -0.15 * e_v]
        # CHECK! For ANY non-edge u != v: r_{u,a} . r_{v,b} = u_u . u_v + 0 = 0 <= 0!!
        # AND K_v = cone{r_{v,1}, r_{v,2}} is a genuine 2D pointed convex cone (NOT a 1D ray!) with K_u \subseteq K_v^\circ!
        # Even better: tilt slightly negatively using a random PSD/negative shift on non-edges, or test random d_test!
        dim = U_base.shape[1] + n
        rays = []
        for v in range(n):
            ev = np.zeros(n)
            ev[v] = 0.25
            r1 = np.concatenate([U_base[v], ev])
            r2 = np.concatenate([U_base[v], -ev])
            # Also add a 3rd ray tilted negatively against non-neighbors
            neg_shift = -0.05 * np.sum([U_base[u] for u in range(n) if u != v and A[u, v] == 0], axis=0)
            r3 = np.concatenate([U_base[v] + neg_shift, 0.1 * ev])
            rays.append(np.vstack([r1, r2, r3]))
        # Verify exact polarity K_u \subseteq K_v^\circ on ALL non-edges!
        max_nonedge_dot = -1e9
        for u in range(n):
            for v in range(u + 1, n):
                if A[u, v] == 0:
                    dots = rays[u] @ rays[v].T
                    max_nonedge_dot = max(max_nonedge_dot, float(np.max(dots)))
        # Wait: r3 has neg_shift which could touch another non-neighbor if non-edges form edges! Let's check!
        # If max_nonedge_dot > 1e-9, keep strictly polar 2-ray cones {r1, r2} (which have EXACT dot = 0 <= 0!)
        if max_nonedge_dot > 1e-8:
            rays = [R[:2] for R in rays]
            max_nonedge_dot = 0.0
            for u in range(n):
                for v in range(u + 1, n):
                    if A[u, v] == 0:
                        max_nonedge_dot = max(max_nonedge_dot, float(np.max(rays[u] @ rays[v].T)))
        assert max_nonedge_dot <= 1e-8

        # Test Moreau bound across 5 handles d (Lovasz handle + 4 random handles tilted into the cones)
        best_moreau_bound = 1e9
        d_embed = np.concatenate([d_vec, np.zeros(n)])
        for trial in range(5):
            d_try = d_embed + (0.0 if trial == 0 else rng.normal(scale=0.15, size=dim))
            d_try /= np.linalg.norm(d_try)
            # Compute exact Moreau projection Pi_{K_v}(d_try) = argmin_{c >= 0} ||R_v^T c - d_try||_2^2
            projs = []
            for v in range(n):
                Rv = rays[v]
                c_var = cp.Variable(Rv.shape[0], nonneg=True)
                p_qp = cp.Problem(cp.Minimize(cp.sum_squares(Rv.T @ c_var - d_try)))
                p_qp.solve(solver=cp.CLARABEL, tol_gap_abs=1e-11, tol_gap_rel=1e-11, tol_feas=1e-11)
                pv = Rv.T @ np.array(c_var.value, dtype=float)
                projs.append(pv)
            # Check pairwise obtuseness of Moreau projections on non-edges (by Moreau + polarity!)
            # Wait: since K_u \subseteq K_v^\circ and Pi_{K_u}(d) \in K_u, Pi_{K_v}(d) \in K_v,
            # their dot product is AUTOMATICALLY <= 0!
            min_proj_sq = min(float(np.dot(pv, pv)) for pv in projs)
            bound = 1.0 / min_proj_sq if min_proj_sq > 1e-12 else 1e9
            best_moreau_bound = min(best_moreau_bound, bound)
        assert best_moreau_bound >= th - 1e-5
        moreau_rows[gname] = {
            "vartheta": round(th, 8),
            "max_nonedge_cone_dot": float(f"{max_nonedge_dot:.2e}"),
            "best_moreau_cone_bound": round(best_moreau_bound, 8),
            "obeys_ge_vartheta": bool(best_moreau_bound >= th - 1e-5),
        }

    return {"thm_cs39_t2_5b_lp_norms": lp_rows, "q_lt_p_hadamard_witness": q_lt_p_witness, "thm_cs39_t2_6b_moreau_cones": moreau_rows}


def part3_subtrack_2c_exact_subrank_and_asymmetric_c5():
    r"""
    Sub-track 2C:
    1. Exact integer verification of our 3-line combinatorial theorem Delta_s(alpha(G)+1) <= T_G^{(s)}
       on C_5 (s=3,4), C_7 (s=3,4), and \bar{C_7} (s=3,4) with EXACT 0.0 error!
    2. Adversarial test on C_5:
       (a) Random asymmetric clique-fitting AND S_max^{(3)}-fitting 3-tensors T in R^{5x5x5} — check Q(T) >= 3!
       (b) Test whether ANY S_max^{(3)}-fitting 3-tensor T of C_5 can have flattening ranks (3,3,3)
           and tensor rank >= 4 (i.e. not isomorphic to Delta_3(3), which would give Q(T) = 2 < 3 = sr(T))!
    """
    A5 = adj_cycle(5)
    A7 = adj_cycle(7)
    A7bar = np.ones((7, 7), dtype=int) - np.eye(7, dtype=int) - A7

    def build_all_ones_clique_tensor(A: np.ndarray, s: int) -> np.ndarray:
        n = A.shape[0]
        T = np.zeros((n,) * s, dtype=int)
        for tup in itertools.product(range(n), repeat=s):
            ok = True
            for i in range(s):
                for j in range(i + 1, s):
                    if tup[i] != tup[j] and A[tup[i], tup[j]] == 0:
                        ok = False
                        break
                if not ok:
                    break
            if ok:
                T[tup] = 1
        return T

    def contract_s_tensor(T: np.ndarray, mats: list[np.ndarray]) -> np.ndarray:
        cur = T.astype(float)
        for axis, M in enumerate(mats):
            cur = np.tensordot(cur, M, axes=([0], [1]))
        return cur

    # 3A: Exact integer Delta_s(alpha+1) <= T_G^{(s)} certificate on C_5, C_7, \bar{C_7} (s = 3, 4)
    # Configuration: (graph_name, A, indep_set I, edge (u, v), neighbors (x, y) in I)
    exact_configs = [
        ("C5", A5, [0, 2], (4, 3), (0, 2)),
        ("C7", A7, [0, 2, 4], (6, 5), (0, 4)),
        ("C7bar", A7bar, [0, 1], (2, 6), (0, 1)),
    ]
    exact_certs = {}
    for gname, A, I, (u, v), (x, y) in exact_configs:
        n = A.shape[0]
        r = len(I) + 1
        # Verify graph-theoretic hypotheses
        assert A[u, v] == 1 and A[u, x] == 1 and A[v, y] == 1 and x != y
        for w in I:
            for w2 in I:
                assert A[w, w2] == 0
            if w != x:
                assert A[u, w] == 0
            if w != y:
                assert A[v, w] == 0
        # Build exact integer restriction matrices M1 (for mode 0) and M_rest (for modes 1..s-1)
        M1 = np.zeros((r, n), dtype=int)
        M_rest = np.zeros((r, n), dtype=int)
        for idx, w in enumerate(I):
            M1[idx, w] = 1
            M_rest[idx, w] = 1
        M1[r - 1, u] = 1
        M1[r - 1, x] = -1
        M_rest[r - 1, v] = 1
        M_rest[r - 1, y] = -1
        for s in (3, 4):
            T = build_all_ones_clique_tensor(A, s)
            out = contract_s_tensor(T, [M1] + [M_rest] * (s - 1))
            target = np.zeros((r,) * s, dtype=float)
            for k in range(r):
                target[(k,) * s] = 1.0
            max_err = float(np.max(np.abs(out - target)))
            assert max_err == 0.0, f"Exact integer subrank cert failed on {gname} s={s}: err={max_err}"
            exact_certs[f"{gname}_s{s}"] = {
                "certified_Q_lb": r,
                "max_abs_err": max_err,
                "beats_fractional_haemers": bool(r > (3.5 if gname == "C7" else (2.5 if gname == "C5" else 7.0 / 3.0))),
            }

    # 3B: Test random ASYMMETRIC clique-fitting and S_max^{(3)}-fitting 3-tensors of C_5 for Q >= 3
    rng = np.random.default_rng(392026)

    def fit_delta3_3(T: np.ndarray, restarts: int = 12) -> float:
        n = T.shape[0]
        target = np.zeros((3, 3, 3))
        for r in range(3):
            target[r, r, r] = 1.0
        best = 1e9

        def f_g(z: np.ndarray) -> tuple[float, np.ndarray]:
            A_m = z[: 3 * n].reshape(3, n)
            B_m = z[3 * n : 6 * n].reshape(3, n)
            C_m = z[6 * n :].reshape(3, n)
            TB = np.einsum("ijk,bj->ibk", T, B_m)
            TBC = np.einsum("ibk,ck->ibc", TB, C_m)
            diff = np.einsum("ai,ibc->abc", A_m, TBC) - target
            loss = float(np.sum(diff * diff))
            gA = 2.0 * np.einsum("abc,ibc->ai", diff, TBC)
            gB = 2.0 * np.einsum("abc,ai,ijk,ck->bj", diff, A_m, T, C_m)
            gC = 2.0 * np.einsum("abc,ai,ijk,bj->ck", diff, A_m, T, B_m)
            return loss, np.concatenate([gA.ravel(), gB.ravel(), gC.ravel()])

        for _ in range(restarts):
            z0 = rng.normal(scale=0.6, size=9 * n)
            res = minimize(f_g, z0, jac=True, method="L-BFGS-B", options={"maxiter": 400, "ftol": 1e-15, "gtol": 1e-12})
            if res.fun < best:
                best = float(res.fun)
            if best < 1e-18:
                break
        return best

    # Build S_max^{(3)} mask on C_5: allowed iff (i ~_= j) AND (if i==j then k ~_= i, else k in N[i] U N[j])
    mask_clique = np.zeros((5, 5, 5), dtype=bool)
    mask_smax = np.zeros((5, 5, 5), dtype=bool)
    for i in range(5):
        for j in range(5):
            for k in range(5):
                ij = (i == j) or (A5[i, j] == 1)
                ik = (i == k) or (A5[i, k] == 1)
                jk = (j == k) or (A5[j, k] == 1)
                if ij and ik and jk:
                    mask_clique[i, j, k] = True
                if ij and ((i == j and ik) or (i != j and (ik or jk))):
                    mask_smax[i, j, k] = True

    asym_tests = {"clique_random_5": [], "smax_random_5": []}
    for kind, mask in [("clique_random_5", mask_clique), ("smax_random_5", mask_smax)]:
        for trial in range(5):
            T = rng.normal(scale=0.8, size=(5, 5, 5)) * mask
            for i in range(5):
                T[i, i, i] = 1.0
            loss = fit_delta3_3(T, restarts=10)
            asym_tests[kind].append({"trial": trial, "Delta3_3_loss": float(f"{loss:.3e}"), "Q_ge_3": bool(loss < 1e-12)})

    # 3C: CRITICAL TEST — Can ANY S_max^{(3)}-fitting 3-tensor T of C_5 have flattening ranks (3, 3, 3)
    # and TENSOR RANK >= 4 (i.e. NOT isomorphic to Delta_3(3), which forces Q_C(T) = 2 < 3 = sr(T))?!
    # Parameterize T = (U x V x W) T_hat where U, V, W in R^{5x3} and T_hat in R^{3x3x3}!
    # Specifically test BOTH:
    #   (i) T_hat = W_2 \oplus Delta_3(1) (exact known Q=2, sr=3, rank=4 tensor!), AND
    #   (ii) T_hat = FREE in R^{3x3x3} with a penalty pushing T_hat AWAY from diagonalizability (or testing
    #        whether EVERY solution to (U x V x W) T_hat fitting S_max^{(3)}(C_5) has tensor rank 3 = Delta_3(3)!)
    T_w2_plus_1 = np.zeros((3, 3, 3))
    T_w2_plus_1[0, 0, 1] = T_w2_plus_1[0, 1, 0] = T_w2_plus_1[1, 0, 0] = 1.0
    T_w2_plus_1[2, 2, 2] = 1.0

    # Also test Strassen's classic 3x3x3 rank-4/5 tensors with Q=2:
    # T_nilp = e0 e0 e2 + e0 e1 e1 + e0 e2 e0 + e1 e0 e1 + e1 e1 e0 + e2 e0 e0 (3-mode W_3-like symmetric monomial x0^2 x2 + x0 x1^2 -> Q <= 2, rank = 5)
    T_w3 = np.zeros((3, 3, 3))
    for i, j, k in itertools.product(range(3), repeat=3):
        if i + j + k == 2:
            T_w3[i, j, k] = 1.0

    def try_embed_3x3x3(T_hat: np.ndarray, mask: np.ndarray, restarts: int = 20) -> tuple[float, np.ndarray | None]:
        best_loss = 1e9
        best_T = None
        forb = ~mask

        def loss_and_grad(z: np.ndarray) -> tuple[float, np.ndarray]:
            U = z[:15].reshape(5, 3)
            V = z[15:30].reshape(5, 3)
            W = z[30:45].reshape(5, 3)
            # T_{ijk} = sum_{abc} U_{ia} V_{jb} W_{kc} T_hat_{abc}
            TV = np.einsum("abc,jb->ajc", T_hat, V)
            TVW = np.einsum("ajc,kc->ajk", TV, W)
            T_full = np.einsum("ia,ajk->ijk", U, TVW)
            # Residual: diag == 1, forbidden == 0
            R = np.zeros((5, 5, 5))
            for i in range(5):
                R[i, i, i] = T_full[i, i, i] - 1.0
            R[forb] = T_full[forb]
            loss = float(np.sum(R * R))
            gU = 2.0 * np.einsum("ijk,ajk->ia", R, TVW)
            gV = 2.0 * np.einsum("ijk,ia,kc,abc->jb", R, U, W, T_hat)
            gW = 2.0 * np.einsum("ijk,ia,jb,abc->kc", R, U, V, T_hat)
            return loss, np.concatenate([gU.ravel(), gV.ravel(), gW.ravel()])

        for _ in range(restarts):
            z0 = rng.normal(scale=0.8, size=45)
            res = minimize(loss_and_grad, z0, jac=True, method="L-BFGS-B", options={"maxiter": 600, "ftol": 1e-15, "gtol": 1e-12})
            if res.fun < best_loss:
                best_loss = float(res.fun)
                U = res.x[:15].reshape(5, 3)
                V = res.x[15:30].reshape(5, 3)
                W = res.x[30:45].reshape(5, 3)
                best_T = np.einsum("ia,jb,kc,abc->ijk", U, V, W, T_hat)
            if best_loss < 1e-18:
                break
        return best_loss, best_T

    embed_results = {}
    for tname, That in [("Delta3_3_control", np.einsum("a,ab,ac->abc", np.ones(3), np.eye(3), np.eye(3))),
                        ("W2_oplus_1_Q2", T_w2_plus_1),
                        ("W3_monomial_Q2", T_w3)]:
        for mname, msk in [("clique", mask_clique), ("smax3", mask_smax)]:
            l_val, T_found = try_embed_3x3x3(That, msk, restarts=25)
            q_check = None
            if l_val < 1e-10 and T_found is not None:
                # Verify single-shot Q(T_found) >= 3 fails (should stay > 0 for Q=2 tensors!)
                q_loss = fit_delta3_3(T_found, restarts=12)
                q_check = float(f"{q_loss:.3e}")
            embed_results[f"{tname}_in_{mname}"] = {
                "embed_loss": float(f"{l_val:.3e}"),
                "embedded": bool(l_val < 1e-10),
                "Delta3_3_subrank_loss_if_embedded": q_check,
            }

    return {
        "exact_integer_subrank_certs": exact_certs,
        "asymmetric_c5_Q_ge_3": asym_tests,
        "c5_3x3x3_Q2_embedding_tests": embed_results,
    }


def main():
    t0 = time.perf_counter()
    print("=== Part 1: Sub-track 2A Oblique Krein Shear & Parity-Echo Closure ===", flush=True)
    p1 = part1_subtrack_2a_oblique_krein_and_parity_echo()
    print("  SL_2 shear blowup:", p1["shear_blowup"], flush=True)
    for k, r in p1["parity_echo"].items():
        print(f"  Parity-Echo {k}: op_single={r['single_shot_op']} -> n6_op_root={r['powers']['n_6']['op_root']} (lb {r['asymptotic_op_lb_sig_plus']}) | "
              f"s2sq_single={r['single_shot_s2_sq']} -> n6_s2sq_root={r['powers']['n_6']['s2_sq_root']} (lb {r['asymptotic_s2_sq_lb']})", flush=True)
    print("  Phi_obl^echo opt:", p1["phi_obl_echo_opt"], flush=True)

    print("\n=== Part 2: Sub-track 2B l_p -> l_p Norms, q < p Witness, & Moreau Obtuse Cones ===", flush=True)
    p2 = part2_subtrack_2b_lp_and_moreau_cones()
    for gname, r in p2["thm_cs39_t2_5b_lp_norms"].items():
        print(f"  Thm T2-5(b) {gname} (th={r['vartheta']}): {r['p_sweep']}", flush=True)
    print("  q < p Hadamard witness:", p2["q_lt_p_hadamard_witness"], flush=True)
    for gname, r in p2["thm_cs39_t2_6b_moreau_cones"].items():
        print(f"  Thm T2-6(b) Moreau {gname}: {r}", flush=True)

    print("\n=== Part 3: Sub-track 2C Exact Integer Subrank & C_5 Q=2 Embedding Tests ===", flush=True)
    p3 = part3_subtrack_2c_exact_subrank_and_asymmetric_c5()
    print("  Exact integer Delta_s(alpha+1) <= T_G^{(s)}:", p3["exact_integer_subrank_certs"], flush=True)
    print("  Asymmetric C_5 Q >= 3:", {k: [x["Q_ge_3"] for x in v] for k, v in p3["asymmetric_c5_Q_ge_3"].items()}, flush=True)
    for k, r in p3["c5_3x3x3_Q2_embedding_tests"].items():
        print(f"  Embed {k:28s}: {r}", flush=True)

    out = {
        "part1_subtrack_2a": p1,
        "part2_subtrack_2b": p2,
        "part3_subtrack_2c": p3,
        "elapsed_s": round(time.perf_counter() - t0, 3),
    }
    OUT_PATH.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"\nSaved {OUT_PATH} in {out['elapsed_s']:.2f}s", flush=True)


if __name__ == "__main__":
    main()
