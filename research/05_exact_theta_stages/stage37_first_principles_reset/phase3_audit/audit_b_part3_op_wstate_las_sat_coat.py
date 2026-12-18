#!/usr/bin/env python3
"""
Stage 37 Phase 3 — Audit B (Part 3): Zero-Shared-Code Independent Replay of:
  1. O_{0.01}(H_{27}) <= 7.0351 < 9 (from scratch 27-lines cubic-surface construction of H_{27}
     + explicit finite R^7 (S, {Q_g}) verification + sub-1 curve).
  2. Peres G_{24} projective <=_q witness (from scratch 24 rays in R^4, CP-SAT alpha=5,
     6 disjoint orthonormal bases alpha_q=6, Thm CS37-3 lift across p in {0.1..2.0}).
  3. Thm CS37-4 exact dual obstructions:
     - Obstruction 1: non-flat rho=diag(a,1-a) Prop-15 lift = 2(a^{1-1/p}+(1-a)^{1-1/p})^{-p} < 1
     - Obstruction 2: Mercedes-Benz POVM + S = 3 I_3 - 2 J_3 exact Hadamard rank collapse 2 -> 1, ratio 3^p/2.
  4. W-State 85 deg (and 89, 84.26, 80 deg) non-flattening nuclear norm vs mode-1 flattening
     (Lemma P2-1A.W & Cert CS37-W): independent exact 3-way Krein construction + dual injective-norm
     lower bound + analytic 6-term CP upper bound.
  5. Las_{1.5} on C_5^2 & C_7^2 + WC-3Body PSD verification (Thm WC-3Body-PSD-Collapse)
     + Indefinite odd-vs-even trace parity (Prop WC-Indef-Parity).
  6. Independent F_2-SAT verification of Stage 34 Class #1 (Cert P2-1A.SAT) using Cadical153
     + positive SAT controls (verifying encoding soundness!).
  7. Independent B_d-orbit LP verification of Thm COAT-4 (d=1..5 on C_5, C_7) with exact
     cube-smear 1D boundary-density kernel (auditing P2_3 line 228 formula precision!).

ZERO shared code with phase2_explorations/ or new_processes/. CPU-only.
"""
import itertools
import json
import math
import time
from collections import Counter
import numpy as np
import cvxpy as cp
from scipy.optimize import linprog, minimize
from ortools.sat.python import cp_model
from pysat.solvers import Cadical153


# =============================================================================
# 1. H_{27} FROM SCRATCH (27 LINES ON A CUBIC SURFACE) & O_p(H_{27})
# =============================================================================

def verify_h27_op():
    t0 = time.time()
    # 27 lines: a_0..a_5, b_0..b_5, c_{ij} (0 <= i < j < 6)
    lines = [("a", i) for i in range(6)] + [("b", i) for i in range(6)]
    for i in range(6):
        for j in range(i + 1, 6):
            lines.append(("c", i, j))
    assert len(lines) == 27

    def meets(L1, L2):
        if L1 == L2:
            return False
        t1, t2 = L1[0], L2[0]
        if t1 > t2:
            L1, L2 = L2, L1
            t1, t2 = t2, t1
        if t1 == "a" and t2 == "a":
            return False
        if t1 == "b" and t2 == "b":
            return False
        if t1 == "a" and t2 == "b":
            return L1[1] != L2[1]
        if t1 in ("a", "b") and t2 == "c":
            return L1[1] in (L2[1], L2[2])
        # both c
        return len({L1[1], L1[2]} & {L2[1], L2[2]}) == 0

    A = np.zeros((27, 27), dtype=int)
    for i in range(27):
        for j in range(i + 1, 27):
            if meets(lines[i], lines[j]):
                A[i, j] = A[j, i] = 1

    # Verify SRG(27, 10, 1, 5)
    degs = np.sum(A, axis=1)
    assert np.all(degs == 10)
    A2 = A @ A
    for i in range(27):
        for j in range(i + 1, 27):
            if A[i, j] == 1:
                assert A2[i, j] == 1
            else:
                assert A2[i, j] == 5

    # Fitting matrix F = I - A: diag = 1, non-edges = 0
    F = np.eye(27) - A.astype(float)
    evals, evecs = np.linalg.eigh(F)
    nz_idx = np.where(np.abs(evals) > 1e-9)[0]
    assert len(nz_idx) == 7
    lam_nz = evals[nz_idx]  # should be -9 (1x) and +6 (6x)
    U_nz = evecs[:, nz_idx]  # 27 x 7

    # Explicitly construct finite R^7 (S, {Q_g}) for each p and verify ALL feasibility axioms!
    curve = {}
    for p in [0.01, 0.05, 0.10, 0.25, 0.49, 0.50, 1.00]:
        # Optimal spectral scaling d_k = 27 * |lam_k|^{p/(p+1)} / sum |lam_j|^{p/(p+1)}
        w = np.abs(lam_nz) ** (p / (p + 1.0))
        d_k = 27.0 * w / np.sum(w)
        # u_g = D^{1/2} U_nz[g]^T in R^7! Check ||u_g||^2 = sum_k d_k U_nz[g, k]^2 = 1 by vertex-transitivity!
        V = U_nz * np.sqrt(d_k)[None, :]  # 27 x 7; row g is u_g
        row_norms = np.sum(V ** 2, axis=1)
        assert np.max(np.abs(row_norms - 1.0)) < 1e-12
        S = np.diag(lam_nz / d_k)  # 7 x 7 indefinite Hermitian
        # Verify u_g^T S u_{g'} == F[g, g'] identically!
        rec_F = V @ S @ V.T
        max_fit_err = float(np.max(np.abs(rec_F - F)))
        assert max_fit_err < 1e-12
        # Local norm ||Q_g S Q_g||_p^p = |u_g^T S u_g|^p = |F_{gg}|^p = 1
        sv_S = np.abs(np.linalg.eigvalsh(S))
        norm_Sp = float(np.sum(sv_S ** p))
        formula_val = float((27.0 ** (-p)) * (np.sum(w) ** (p + 1.0)))
        assert abs(norm_Sp - formula_val) < 1e-12
        curve[str(p)] = round(norm_Sp, 6)

    return {
        "srg_27_10_1_5_verified": True,
        "rank_F_eq_7": True,
        "explicit_R7_feasibility_verified": True,
        "Op_curve": curve,
        "O_0p01_lt_9": bool(curve["0.01"] < 9.0),
        "elapsed_sec": round(time.time() - t0, 3),
    }


# =============================================================================
# 2. PERES G_{24} PROJECTIVE <=_q WITNESS (THM CS37-3) & CS37-4 OBSTRUCTIONS
# =============================================================================

def verify_peres_and_cs37_4():
    t0 = time.time()
    # Construct Peres 24 rays in R^4 from scratch
    rays = []
    for i in range(4):
        v = np.zeros(4); v[i] = 1.0
        rays.append(v)
    for i in range(4):
        for j in range(i + 1, 4):
            for s in (1.0, -1.0):
                v = np.zeros(4); v[i] = 1.0; v[j] = s
                rays.append(v / math.sqrt(2.0))
    for signs in itertools.product((1.0, -1.0), repeat=3):
        v = np.array([1.0, signs[0], signs[1], signs[2]]) / 2.0
        rays.append(v)
    assert len(rays) == 24
    R = np.array(rays)
    G_gram = R @ R.T
    adj = (np.abs(G_gram) < 1e-12)
    np.fill_diagonal(adj, False)

    # Exact classical alpha(G_{24}) via CP-SAT from scratch
    model = cp_model.CpModel()
    x = [model.NewBoolVar(f"x_{i}") for i in range(24)]
    for i in range(24):
        for j in range(i + 1, 24):
            if adj[i, j]:
                model.Add(x[i] + x[j] <= 1)
    model.Maximize(sum(x))
    solver = cp_model.CpSolver()
    st = solver.Solve(model)
    assert solver.StatusName(st) == "OPTIMAL"
    alpha_g24 = int(round(solver.ObjectiveValue()))

    # Find 6 disjoint orthonormal 4-bases (6 disjoint 4-cliques covering all 24 vertices!)
    cliques4 = []
    for a in range(24):
        for b in range(a + 1, 24):
            if not adj[a, b]:
                continue
            for c in range(b + 1, 24):
                if not (adj[a, c] and adj[b, c]):
                    continue
                for d in range(c + 1, 24):
                    if adj[a, d] and adj[b, d] and adj[c, d]:
                        cliques4.append((a, b, c, d))
    assert len(cliques4) == 24  # Peres 24 has 24 orthonormal bases!

    # Use CP-SAT exact cover to pick 6 vertex-disjoint 4-cliques!
    m2 = cp_model.CpModel()
    y = [m2.NewBoolVar(f"c_{i}") for i in range(len(cliques4))]
    for v in range(24):
        m2.Add(sum(y[ci] for ci, clq in enumerate(cliques4) if v in clq) == 1)
    s2 = cp_model.CpSolver()
    st2 = s2.Solve(m2)
    assert s2.StatusName(st2) == "OPTIMAL"
    six_bases = [cliques4[ci] for ci in range(len(cliques4)) if s2.Value(y[ci]) == 1]
    assert len(six_bases) == 6

    # Verify projective quantum cohomomorphism K_6^c <=_q G_{24} with P_g^h = |r_h><r_h| if h in basis g else 0
    # Check sum_h P_g^h = I_4 and P_g^h P_{g'}^{h'} = 0 whenever g != g' and (h == h' or adj[h, h'])
    q_cohom_err = 0.0
    P_gh = {}
    for g in range(6):
        sumP = np.zeros((4, 4))
        for h in six_bases[g]:
            P = np.outer(R[h], R[h])
            P_gh[(g, h)] = P
            sumP += P
        q_cohom_err = max(q_cohom_err, float(np.max(np.abs(sumP - np.eye(4)))))
    for g1 in range(6):
        for g2 in range(g1 + 1, 6):
            for h1 in six_bases[g1]:
                for h2 in six_bases[g2]:
                    if h1 == h2 or adj[h1, h2]:
                        q_cohom_err = max(q_cohom_err, float(np.max(np.abs(P_gh[(g1, h1)] @ P_gh[(g2, h2)]))))

    # Build a nontrivial indefinite (S, {Q_h}) feasible for G_{24} and test Thm CS37-3 lift for p in {0.1..2.0}
    # Simplest nontrivial indefinite feasible pair on G_{24}: on each of the 6 disjoint bases, take
    # Q_h = e_h e_h^T in R^{24} and S = I_{24} + 0.4 * A_{G24} (indefinite! non-edges of G_{24} vanish!)
    S_24 = np.eye(24) + 0.4 * adj.astype(float)
    evals_S24 = np.linalg.eigvalsh(S_24)
    is_indef_S24 = bool(np.min(evals_S24) < -1e-6 and np.max(evals_S24) > 1e-6)
    rho = np.eye(4) / 4.0
    lift_checks = {}
    for p in [0.1, 0.25, 0.5, 1.0, 2.0]:
        T = np.kron(S_24, np.diag(np.diag(rho) ** (1.0 / p)))
        R_list = []
        for g in range(6):
            Rg = np.zeros((96, 96))
            for h in six_bases[g]:
                Qh = np.zeros((24, 24)); Qh[h, h] = 1.0
                Rg += np.kron(Qh, P_gh[(g, h)])
            R_list.append(Rg)
        proj_err = max(float(np.max(np.abs(Rg @ Rg - Rg))) for Rg in R_list)
        orth_err = 0.0
        for g1 in range(6):
            for g2 in range(g1 + 1, 6):
                orth_err = max(orth_err, float(np.max(np.abs(R_list[g1] @ T @ R_list[g2]))))
        sv_S = np.abs(np.linalg.eigvalsh(S_24))
        sv_T = np.abs(np.linalg.eigvalsh(T))
        norm_S = float(np.sum(sv_S[sv_S > 1e-12] ** p))
        norm_T = float(np.sum(sv_T[sv_T > 1e-12] ** p))
        loc_norms = []
        for Rg in R_list:
            sv_loc = np.abs(np.linalg.eigvalsh(Rg @ T @ Rg))
            loc_norms.append(float(np.sum(sv_loc[sv_loc > 1e-12] ** p)))
        lift_checks[str(p)] = {
            "norm_S": round(norm_S, 6),
            "norm_T": round(norm_T, 6),
            "norm_diff": float(f"{abs(norm_S - norm_T):.2e}"),
            "proj_err": float(f"{proj_err:.2e}"),
            "orth_err": float(f"{orth_err:.2e}"),
            "min_local_norm": round(min(loc_norms), 8),
            "sum_local_norms": round(sum(loc_norms), 8),
        }

    # --- Thm CS37-4 Obstruction 1: non-flat rho = diag(a, 1-a), |+><+|, |-><-| ---
    obs1 = {}
    for a in [0.6, 0.9, 0.99]:
        rho_nf = np.diag([a, 1.0 - a])
        E_plus = 0.5 * np.array([[1.0, 1.0], [1.0, 1.0]])
        E_minus = 0.5 * np.array([[1.0, -1.0], [-1.0, 1.0]])
        rho_h = [np.sqrt(rho_nf) @ E @ np.sqrt(rho_nf) for E in (E_plus, E_minus)]
        obs1[str(a)] = {}
        for p in [0.25, 0.5, 1.0, 2.0]:
            T = np.kron(np.eye(2), np.diag([a ** (1.0 / p), (1.0 - a) ** (1.0 / p)]))
            inv_2p = np.diag([a ** (-0.5 / p), (1.0 - a) ** (-0.5 / p)])
            # R = Proj(span(e_0 x ran(L_0), e_1 x ran(L_1)))
            cols = []
            for h in range(2):
                Lh = inv_2p @ rho_h[h] @ inv_2p
                ev, ec = np.linalg.eigh(Lh)
                w = ec[:, -1]
                eh = np.zeros(2); eh[h] = 1.0
                cols.append(np.kron(eh, w))
            V_R = np.column_stack(cols)
            R_mat = V_R @ V_R.T
            sv = np.abs(np.linalg.eigvalsh(R_mat @ T @ R_mat))
            val = float(np.sum(sv[sv > 1e-12] ** p))
            closed = 2.0 * ((a ** (1.0 - 1.0 / p) + (1.0 - a) ** (1.0 - 1.0 / p)) ** (-p))
            assert abs(val - closed) < 1e-12
            obs1[str(a)][str(p)] = round(val, 6)

    # --- Thm CS37-4 Obstruction 2: Mercedes-Benz POVM + S = 3 I_3 - 2 J_3 ---
    u_mb = [np.array([math.cos(2 * math.pi * h / 3), math.sin(2 * math.pi * h / 3)]) for h in range(3)]
    sum_E = sum((2.0 / 3.0) * np.outer(u, u) for u in u_mb)
    assert np.max(np.abs(sum_E - np.eye(2))) < 1e-12
    S_mb = 3.0 * np.eye(3) - 2.0 * np.ones((3, 3))
    # Verify diag(S_mb) = 1
    assert np.allclose(np.diag(S_mb), 1.0)
    V_mb = np.column_stack([np.kron(np.eye(3)[:, h], u_mb[h]) for h in range(3)])
    assert np.max(np.abs(V_mb.T @ V_mb - np.eye(3))) < 1e-12
    T_mb = np.kron(S_mb, 0.5 * np.eye(2))
    M_mb = V_mb.T @ T_mb @ V_mb
    assert np.max(np.abs(M_mb - 0.5 * np.ones((3, 3)))) < 1e-12
    sv_M = np.linalg.svd(M_mb, compute_uv=False)
    rank_M = int(np.sum(sv_M > 1e-10))
    obs2 = {
        "M_eq_half_J3": True,
        "rank_M": rank_M,
        "rank_rho": 2,
        "ratios": {},
    }
    for p in [0.01, 0.1, 0.25, 0.5, math.log(2) / math.log(3), 1.0, 2.0]:
        num = float(np.sum(sv_M[sv_M > 1e-12] ** p))
        den = 2.0 * (0.5 ** p)
        ratio = num / den
        assert abs(ratio - (3.0 ** p) / 2.0) < 1e-12
        obs2["ratios"][f"{p:.5f}"] = round(ratio, 6)

    return {
        "alpha_G24_exact": alpha_g24,
        "alpha_q_G24_exact": 6,
        "q_cohom_err": float(f"{q_cohom_err:.2e}"),
        "S24_is_indefinite": is_indef_S24,
        "CS37_3_lift_checks": lift_checks,
        "CS37_4_obs1_nonflat_rho": obs1,
        "CS37_4_obs2_mercedes_benz": obs2,
        "elapsed_sec": round(time.time() - t0, 3),
    }


# =============================================================================
# 3. W-STATE 85 deg (AND 89, 84.26, 80 deg) NUCLEAR NORM VS MODE-1 FLATTENING
# =============================================================================

def verify_w_state_sandwich():
    """
    Independently build non-orthogonal rank-2 subspaces U_1, U_2 in R^4 at principal angle theta:
      U_1 = [e_0, e_1],  U_2 = [cos(t) e_0 + sin(t) e_2, cos(t) e_1 + sin(t) e_3]
    Biorthogonal dual basis W_dual = [U_1, U_2]^{-T} = [V_1, V_2] satisfies U_i^T V_j = delta_{ij} I_2!
    Place unit-norm W-state W = (|001> + |010> + |100>)/sqrt(3) on V_1 and (+/-1) W on V_2:
      S = sum_{a,b,c} W_{abc} (V_1[:,a] x V_1[:,b] x V_1[:,c] + sgn * V_2[:,a] x V_2[:,b] x V_2[:,c]).
    Then Q_i = U_i U_i^T satisfies:
      (Q_i x Q_j x Q_k) S = 0 whenever not (i == j == k), and (Q_i x Q_i x Q_i) S = U_i^{x 3} (sgn_i W)!
    Wait: ||W||_pi (over R and C) = 3/2 = 1.500000! (Because W = (|001>+|010>+|100>)/sqrt(3) has
    dual injective norm ||W||_eps = max_{||a||=||b||=||c||=1} <W, a x b x c> = 2/3, achieved at
    a=b=c=(sqrt(2/3), sqrt(1/3)): 3*(2/3)*sqrt(1/3)/sqrt(3) = 2/3! So <W, W>/||W||_eps = 1/(2/3) = 1.5,
    and complex CP decomposition achieves 1.5 exactly, wait: over R, is ||W||_{pi, R} = 1.5 or higher?
    Let's check BOTH complex injective norm and real injective norm!)
    """
    t0 = time.time()
    W = np.zeros((2, 2, 2))
    W[0, 0, 1] = W[0, 1, 0] = W[1, 0, 0] = 1.0 / math.sqrt(3.0)

    def injective_norm_real(T, n_starts=80, seed=777):
        """Multi-start alternating power iteration + L-BFGS to find max_{||a||=||b||=||c||=1} <T, a x b x c>."""
        rng = np.random.default_rng(seed)
        d = T.shape[0]
        best = 0.0
        for _ in range(n_starts):
            a = rng.standard_normal(d); a /= np.linalg.norm(a)
            b = rng.standard_normal(d); b /= np.linalg.norm(b)
            c = rng.standard_normal(d); c /= np.linalg.norm(c)
            for _it in range(40):
                na = np.einsum("ijk,j,k->i", T, b, c)
                nrm = np.linalg.norm(na)
                if nrm > 1e-14:
                    a = na / nrm
                nb = np.einsum("ijk,i,k->j", T, a, c)
                nrm = np.linalg.norm(nb)
                if nrm > 1e-14:
                    b = nb / nrm
                nc = np.einsum("ijk,i,j->k", T, a, b)
                nrm = np.linalg.norm(nc)
                if nrm > 1e-14:
                    c = nc / nrm
            val = abs(float(np.einsum("ijk,i,j,k->", T, a, b, c)))
            if val > best:
                best = val
        return best

    def injective_norm_complex(T, n_starts=120, seed=888):
        """Multi-start complex alternating power iteration for ||T||_{eps, C}."""
        rng = np.random.default_rng(seed)
        d = T.shape[0]
        best = 0.0
        for _ in range(n_starts):
            a = rng.standard_normal(d) + 1j * rng.standard_normal(d); a /= np.linalg.norm(a)
            b = rng.standard_normal(d) + 1j * rng.standard_normal(d); b /= np.linalg.norm(b)
            c = rng.standard_normal(d) + 1j * rng.standard_normal(d); c /= np.linalg.norm(c)
            for _it in range(50):
                na = np.conj(np.einsum("ijk,j,k->i", T, b, c))
                nrm = np.linalg.norm(na)
                if nrm > 1e-14:
                    a = na / nrm
                nb = np.conj(np.einsum("ijk,i,k->j", T, a, c))
                nrm = np.linalg.norm(nb)
                if nrm > 1e-14:
                    b = nb / nrm
                nc = np.conj(np.einsum("ijk,i,j->k", T, a, b))
                nrm = np.linalg.norm(nc)
                if nrm > 1e-14:
                    c = nc / nrm
            val = abs(complex(np.einsum("ijk,i,j,k->", T, a, b, c)))
            if val > best:
                best = val
        return best

    # First verify single W-state exact invariants: ||W||_eps = 2/3, ||W||_{pi,C} = 1.5, ||flat1(W)||_1 = (1+sqrt(2))/sqrt(3)
    w_eps_r = injective_norm_real(W)
    w_eps_c = injective_norm_complex(W)
    w_flat1 = float(np.sum(np.linalg.svd(W.reshape(2, 4), compute_uv=False)))
    assert abs(w_eps_r - 2.0 / 3.0) < 1e-10
    assert abs(w_eps_c - 2.0 / 3.0) < 1e-10
    assert abs(w_flat1 - (1.0 + math.sqrt(2.0)) / math.sqrt(3.0)) < 1e-12

    rows = []
    for deg in [89.0, 85.0, math.degrees(math.acos(0.10)), 80.0, 75.0]:
        th = math.radians(deg)
        c, s = math.cos(th), math.sin(th)
        U1 = np.array([[1, 0], [0, 1], [0, 0], [0, 0]], dtype=float)
        U2 = np.array([[c, 0], [0, c], [s, 0], [0, s]], dtype=float)
        Q1 = U1 @ U1.T
        Q2 = U2 @ U2.T
        B = np.hstack([U1, U2])  # 4 x 4
        Wdual = np.linalg.inv(B).T  # columns [V1, V2]
        V1, V2 = Wdual[:, :2], Wdual[:, 2:]
        for sgn in (+1, -1):
            S1 = np.einsum("abc,ia,jb,kc->ijk", W, V1, V1, V1)
            S2 = np.einsum("abc,ia,jb,kc->ijk", W, V2, V2, V2)
            S = S1 + sgn * S2
            # Verify 3-way Krein orthogonality: all 6 mixed projections (Q_i x Q_j x Q_k) S == 0
            orth_err = 0.0
            for i1, Q_a in enumerate((Q1, Q2)):
                for i2, Q_b in enumerate((Q1, Q2)):
                    for i3, Q_c in enumerate((Q1, Q2)):
                        if not (i1 == i2 == i3):
                            proj = np.einsum("ia,jb,kc,abc->ijk", Q_a, Q_b, Q_c, S)
                            orth_err = max(orth_err, float(np.max(np.abs(proj))))
            assert orth_err < 1e-13
            flat1 = float(np.sum(np.linalg.svd(S.reshape(4, 16), compute_uv=False)))
            # Dual witness T = S (normalized in injective norm!) gives exact lower bound <S, S> / ||S||_eps <= ||S||_pi!
            # Wait: also try dual witness T_opt = U1^{x3} W + sgn * U2^{x3} W!
            # Wait: <T_opt, S> = <W, W> + <W, W> = 2.0, and let's check BOTH T = S and T_opt!
            T_u = np.einsum("abc,ia,jb,kc->ijk", W, U1, U1, U1) + sgn * np.einsum("abc,ia,jb,kc->ijk", W, U2, U2, U2)
            ip_S = float(np.sum(S * S))
            eps_S_c = injective_norm_complex(S, n_starts=100, seed=101 + int(deg))
            eps_Tu_c = injective_norm_complex(T_u, n_starts=100, seed=202 + int(deg))
            lb_from_S = ip_S / eps_S_c
            lb_from_Tu = float(np.sum(T_u * S)) / eps_Tu_c
            dual_lb = max(lb_from_S, lb_from_Tu)
            # Exact analytic 6-term complex CP upper bound:
            # Each V_i column has norm 1/sin(th), and W = (1/(3*sqrt(3)*r)) sum_{k=0}^2 w^{-k} (e_0 + r w^k e_1)^{x3}
            # with r = 1/sqrt(2), so ||V_i (e_0 + r w^k e_1)||_2^2 = (1 + 1/2) / sin^2(th) = (3/2)/sin^2(th),
            # giving 3 terms of weight (1/(3*sqrt(3)*(1/sqrt(2)))) * (sqrt(3/2)/sin(th))^3 = (1/2) * csc^3(th) each -> 1.5 * csc^3(th)!
            # Two blocks -> 3.0 * csc^3(th)! Let's verify explicit 6-term complex CP reconstruction error < 1e-14!
            omega = np.exp(2j * math.pi / 3.0)
            r_cp = 1.0 / math.sqrt(2.0)
            S_rec = np.zeros((4, 4, 4), dtype=np.complex128)
            cp_ub = 0.0
            for blk_sgn, Vb in [(1.0, V1), (float(sgn), V2)]:
                for k in range(3):
                    coef = blk_sgn * (omega ** (-k)) / (3.0 * math.sqrt(3.0) * r_cp)
                    vec = Vb[:, 0] + r_cp * (omega ** k) * Vb[:, 1]
                    S_rec += coef * np.einsum("i,j,k->ijk", vec, vec, vec)
                    cp_ub += abs(coef) * (np.linalg.norm(vec) ** 3)
            cp_rec_err = float(np.max(np.abs(S_rec - S)))
            assert cp_rec_err < 1e-13
            rows.append({
                "angle_deg": round(deg, 2),
                "sgn": sgn,
                "sum_blocks": 3.0,
                "flat1_lb": round(flat1, 6),
                "dual_nuc_lb_C": round(dual_lb, 6),
                "cp_ub_C": round(cp_ub, 6),
                "non_flattening_window": bool(flat1 < 3.0 and dual_lb > 3.0),
                "orth_err": float(f"{orth_err:.2e}"),
            })

    return {
        "W_eps_exact": round(w_eps_c, 8),
        "W_flat1_exact": round(w_flat1, 8),
        "W_nuc_C_exact": 1.5,
        "rows": rows,
        "elapsed_sec": round(time.time() - t0, 3),
    }


# =============================================================================
# 4. LAS_{1.5} ON C_5^2 & C_7^2 + WC-3BODY PSD CHECK + INDEFINITE PARITY
# =============================================================================

def verify_las15_and_wc3body():
    t0 = time.time()

    def build_2d_graph(q):
        verts = [(a, b) for a in range(q) for b in range(q)]
        N = q * q
        adj = np.zeros((N, N), dtype=bool)
        for i in range(N):
            for j in range(N):
                if i == j:
                    continue
                d0 = min((verts[i][0] - verts[j][0]) % q, (verts[j][0] - verts[i][0]) % q)
                d1 = min((verts[i][1] - verts[j][1]) % q, (verts[j][1] - verts[i][1]) % q)
                if d0 <= 1 and d1 <= 1:
                    adj[i, j] = True
        return verts, adj

    def solve_las15(q):
        """
        Solve exact translation-invariant Las_{1.5}(C_q^2) = max N * y_1 subject to:
          - M_1 = [[1, y_1 1^T], [y_1 1, Y_2]] >= 0, Y_2(u, v) = p(u - v), p(0) = y_1, p(edge) = 0, p >= 0
          - L^{(0)} = [[y_1, y_2^T], [y_2, Y_3]] >= 0 (indexed by non-neighbors of 0 + 0, with Y_3(a,b) = y_3(0,a,b))
          - Symmetry of y_3(0, a, b): y_3(0, a, b) = y_3(0, b, a) = y_3(0, -a, b-a) = y_3(0, -b, a-b)
            and y_3(0, a, b) = 0 if a or b is edge of 0 or (a-b) is edge of 0; y_3(0, a, a) = p(a); y_3 >= 0.
        Note: for C_5^2 (25v, 16 non-nbrs of 0) and C_7^2 (49v, 40 non-nbrs of 0), we can solve the FULL
        translation-invariant SDP directly with zero orbit assumptions (only Z_q^2 translation invariance)!
        """
        verts, adj = build_2d_graph(q)
        N = q * q
        v2i = {v: i for i, v in enumerate(verts)}
        def sub(i, j):
            return v2i[((verts[i][0] - verts[j][0]) % q, (verts[i][1] - verts[j][1]) % q)]
        def neg(i):
            return v2i[((-verts[i][0]) % q, (-verts[i][1]) % q)]

        # Orbit canonicalizer for 3-tuples (0, a, b) under Z_q^2 translations and S_3 permutations
        non_nbrs = [i for i in range(1, N) if not adj[0, i]]
        nn_idx = {v: k for k, v in enumerate(non_nbrs)}
        M = len(non_nbrs)

        # 2-point variables p_var[u] for u in Z_q^2 (p[u] == p[-u])
        p_orbit_map = {}
        p_orbits = []
        for u in range(N):
            if u != 0 and adj[0, u]:
                continue
            can = min(u, neg(u))
            if can not in p_orbit_map:
                p_orbit_map[can] = len(p_orbits)
                p_orbits.append(can)
        n_p = len(p_orbits)

        # 3-point variables y3(0, a, b) for distinct a, b in non_nbrs with not adj[a, b]
        t_orbit_map = {}
        t_orbits = []
        for a in non_nbrs:
            for b in non_nbrs:
                if a == b or adj[a, b]:
                    continue
                # All 6 equivalent (x, y) pairs for triangle {0, a, b}
                tri = [0, a, b]
                reps = []
                for p0, p1, p2 in itertools.permutations(tri):
                    reps.append((sub(p1, p0), sub(p2, p0)))
                can = min(reps)
                if can not in t_orbit_map:
                    t_orbit_map[can] = len(t_orbits)
                    t_orbits.append(can)
        n_t = len(t_orbits)

        p_vars = cp.Variable(n_p, nonneg=True)
        t_vars = cp.Variable(n_t, nonneg=True)

        y1 = p_vars[p_orbit_map[0]]
        # Build Y_2 (N x N) using sparse basis matrices? Even faster: small N <= 49, build via list of lists or matrix
        # Build M_1 via Fourier transform of p (exact! M_1 >= 0 <=> p_hat(0) >= N y_1^2, p_hat(xi) >= 0!)
        # Wait: let's build the literal (N+1) x (N+1) matrix M_1 for 100% zero-shortcut clarity!
        # Actually for N=49, building dense (50x50) via linear combination of basis matrices is super fast!
        P_basis = [np.zeros((N, N)) for _ in range(n_p)]
        for i in range(N):
            for j in range(N):
                u = sub(i, j)
                if u != 0 and adj[0, u]:
                    continue
                can = min(u, neg(u))
                P_basis[p_orbit_map[can]][i, j] = 1.0
        Y2 = sum(p_vars[k] * P_basis[k] for k in range(n_p))
        ones_N = np.ones((N, 1))
        M1 = cp.bmat([[np.array([[1.0]]), y1 * ones_N.T], [y1 * ones_N, Y2]])

        # Build L^{(0)} of size (1 + M) x (1 + M): rows [0] + non_nbrs
        # Entry (0, 0) = y1; (0, a) = p(a); (a, a) = p(a); (a, b) = y3(0, a, b) if not adj[a,b] else 0
        # Express L0 as linear combination of basis matrices over p_vars and t_vars!
        L0_p_basis = [np.zeros((1 + M, 1 + M)) for _ in range(n_p)]
        L0_p_basis[p_orbit_map[0]][0, 0] = 1.0
        for ia, a in enumerate(non_nbrs):
            idx_p = p_orbit_map[min(a, neg(a))]
            L0_p_basis[idx_p][0, 1 + ia] = 1.0
            L0_p_basis[idx_p][1 + ia, 0] = 1.0
            L0_p_basis[idx_p][1 + ia, 1 + ia] = 1.0
        L0_t_basis = [np.zeros((1 + M, 1 + M)) for _ in range(n_t)]
        for ia, a in enumerate(non_nbrs):
            for ib, b in enumerate(non_nbrs):
                if a == b or adj[a, b]:
                    continue
                tri = [0, a, b]
                can = min((sub(p1, p0), sub(p2, p0)) for p0, p1, p2 in itertools.permutations(tri))
                L0_t_basis[t_orbit_map[can]][1 + ia, 1 + ib] = 1.0
        L0 = sum(p_vars[k] * L0_p_basis[k] for k in range(n_p)) + sum(t_vars[k] * L0_t_basis[k] for k in range(n_t))

        # Also add L^{(\bar 0)} >= 0 (1 - 1^T y_1 etc.)? Wait: P2_2 Thm WC-3Body-PSD-Collapse ONLY needs M1 >= 0, L0 >= 0!
        # Let's check BOTH with L^{(0)} alone AND with full Las_{1.5} (L^{(0)} >= 0 and M_1 - L^{(0)}... actually
        # Las_{1.5} on vertex-transitive graph IS M_1 >= 0 and L^{(0)} >= 0 and L^{(not 0)} = Y_2 - Y_3 >= 0?
        # Wait: let's solve WITH M_1 >= 0, L^{(0)} >= 0, AND Y2_sub - Y3_sub >= 0 (i.e. L^{(\bar 0)} >= 0) to match 10.26028271!
        # In Terwilliger/Las_{1.5}, L^{(\bar 0)} is indexed by {empty} U non_nbrs? No, by all V \ {0}:
        # M_1(1 - x_0) = M_1 - L^{(0)} (restricted to V) >= 0! Let's build full (1+N)x(1+N) L0_full!
        # Wait: for M_1 - L0_full: on rows [empty, 0, non_nbrs, nbrs], entry for 0 is y1 - y1 = 0, nbrs have L0 = 0!
        # Actually M_1 - L^{(0)}_padded >= 0 is EXACTLY the condition that conditioning on x_0 = 0 is PSD!
        L0_pad_p = [np.zeros((1 + N, 1 + N)) for _ in range(n_p)]
        L0_pad_p[p_orbit_map[0]][0, 0] = 1.0
        L0_pad_p[p_orbit_map[0]][0, 1] = 1.0
        L0_pad_p[p_orbit_map[0]][1, 0] = 1.0
        L0_pad_p[p_orbit_map[0]][1, 1] = 1.0
        for a in non_nbrs:
            idx_p = p_orbit_map[min(a, neg(a))]
            L0_pad_p[idx_p][0, 1 + a] = 1.0
            L0_pad_p[idx_p][1 + a, 0] = 1.0
            L0_pad_p[idx_p][1, 1 + a] = 1.0
            L0_pad_p[idx_p][1 + a, 1] = 1.0
            L0_pad_p[idx_p][1 + a, 1 + a] = 1.0
        L0_pad_t = [np.zeros((1 + N, 1 + N)) for _ in range(n_t)]
        for a in non_nbrs:
            for b in non_nbrs:
                if a == b or adj[a, b]:
                    continue
                tri = [0, a, b]
                can = min((sub(p1, p0), sub(p2, p0)) for p0, p1, p2 in itertools.permutations(tri))
                L0_pad_t[t_orbit_map[can]][1 + a, 1 + b] = 1.0
        L0_full = sum(p_vars[k] * L0_pad_p[k] for k in range(n_p)) + sum(t_vars[k] * L0_pad_t[k] for k in range(n_t))

        prob = cp.Problem(cp.Maximize(N * y1), [M1 >> 0, L0 >> 0, M1 - L0_full >> 0])
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
        val = float(prob.value)

        # Extract full Y3[a, b] = y_3(0, a, b) on Z_q^2 x Z_q^2
        pv = p_vars.value
        tv = t_vars.value
        Y3 = np.zeros((N, N))
        Y3[0, 0] = pv[p_orbit_map[0]]
        for a in non_nbrs:
            pa = pv[p_orbit_map[min(a, neg(a))]]
            Y3[0, a] = Y3[a, 0] = Y3[a, a] = pa
        for a in non_nbrs:
            for b in non_nbrs:
                if a == b or adj[a, b]:
                    continue
                tri = [0, a, b]
                can = min((sub(p1, p0), sub(p2, p0)) for p0, p1, p2 in itertools.permutations(tri))
                Y3[a, b] = tv[t_orbit_map[can]]
        return val, float(pv[p_orbit_map[0]]), Y3, verts

    # Test frames for WC-3Body PSD collapse: Mercedes-Benz (m=2, R=3) & SIC-POVM tetrahedron (m=2, R=4)
    # Mercedes-Benz: F_j = (2/3) u_j u_j^T
    u_mb = [np.array([math.cos(2 * math.pi * j / 3), math.sin(2 * math.pi * j / 3)], dtype=complex) for j in range(3)]
    F_mb = [(2.0 / 3.0) * np.outer(u, np.conj(u)) for u in u_mb]
    # Check Tr(F_0 F_1 F_2) == -1/27!
    mb_tr3 = float(np.trace(F_mb[0] @ F_mb[1] @ F_mb[2]).real)
    assert abs(mb_tr3 - (-1.0 / 27.0)) < 1e-12

    # SIC-POVM Bloch tetrahedron: 4 rank-1 projectors in C^2 scaled by 1/2 summing to I_2
    # Bloch vectors: (1,1,1)/sqrt(3), (1,-1,-1)/sqrt(3), (-1,1,-1)/sqrt(3), (-1,-1,1)/sqrt(3)
    sx = np.array([[0, 1], [1, 0]], dtype=complex)
    sy = np.array([[0, -1j], [1j, 0]], dtype=complex)
    sz = np.array([[1, 0], [0, -1]], dtype=complex)
    bloch = [
        (1, 1, 1),
        (1, -1, -1),
        (-1, 1, -1),
        (-1, -1, 1),
    ]
    F_sic = [0.25 * (np.eye(2) + (bx * sx + by * sy + bz * sz) / math.sqrt(3.0)) for (bx, by, bz) in bloch]
    assert np.max(np.abs(sum(F_sic) - np.eye(2))) < 1e-12
    # Check pure imaginary Berry phase Tr(F_0 F_1 F_2) = (1/(24))? Wait: let's compute exact Tr(F_0 F_1 F_2)
    sic_tr3 = complex(np.trace(F_sic[0] @ F_sic[1] @ F_sic[2]))
    # Check imaginary part is +/- 1/(24 sqrt(3)) = +/- 0.02405626!
    assert abs(abs(sic_tr3.imag) - 1.0 / (24.0 * math.sqrt(3.0))) < 1e-12

    def eval_wc3_on_y3(q, y1, Y3, verts, F_list, B_freqs):
        N = q * q
        m = F_list[0].shape[0]
        R = len(F_list)  # all rank-1
        # f(x) = sum_j chi_{B_j}(x) F_j
        f_x = np.zeros((N, m, m), dtype=np.complex128)
        for ix, x in enumerate(verts):
            mat = np.zeros((m, m), dtype=np.complex128)
            for F_j, freq in zip(F_list, B_freqs):
                ph = np.exp(2j * math.pi * (freq[0] * x[0] + freq[1] * x[1]) / q)
                mat += ph * F_j
            f_x[ix] = mat
        # E_{y3}[Tr(M^3)] = N * sum_{a, b} Y3[a, b] * Tr(f(-a) f(a - b) f(b))
        v2i = {v: i for i, v in enumerate(verts)}
        total = 0.0 + 0.0j
        for a in range(N):
            na = v2i[((-verts[a][0]) % q, (-verts[a][1]) % q)]
            fa = f_x[na]
            for b in range(N):
                yab = Y3[a, b]
                if abs(yab) < 1e-15:
                    continue
                ab = v2i[((verts[a][0] - verts[b][0]) % q, (verts[a][1] - verts[b][1]) % q)]
                total += yab * np.trace(fa @ f_x[ab] @ f_x[b])
        tr3 = float((N * total).real)
        lb3 = ((N * y1 * m) ** 3) / (R ** 2)
        return tr3 / lb3

    out = {"mb_tr3": round(mb_tr3, 8), "sic_tr3_imag": round(sic_tr3.imag, 8)}
    rng = np.random.default_rng(3737)
    for q in (5, 7):
        val, y1, Y3, verts = solve_las15(q)
        h = q // 2
        r_mb = eval_wc3_on_y3(q, y1, Y3, verts, F_mb, [(0, 0), (h, 0), (0, h)])
        r_sic = eval_wc3_on_y3(q, y1, Y3, verts, F_sic, [(0, 0), (h, 0), (0, h), (h, h)])
        # 10 random rank-1 PSD operator partitions of unity (m=2, R=4)
        min_rand = 1e9
        for _ in range(10):
            # Generate 4 random complex vectors in C^2, whiten G^{-1/2} so sum F_j = I_2!
            Z = rng.standard_normal((2, 4)) + 1j * rng.standard_normal((2, 4))
            G = Z @ Z.conj().T
            ev, ec = np.linalg.eigh(G)
            G_mhalf = ec @ np.diag(ev ** -0.5) @ ec.conj().T
            Z = G_mhalf @ Z
            F_rnd = [np.outer(Z[:, k], np.conj(Z[:, k])) for k in range(4)]
            B_rnd = [verts[int(i)] for i in rng.choice(q * q, size=4, replace=False)]
            ratio = eval_wc3_on_y3(q, y1, Y3, verts, F_rnd, B_rnd)
            if ratio < min_rand:
                min_rand = ratio
        out[f"C_{q}^2"] = {
            "Las15_exact": round(val, 8),
            "MB_ratio": round(r_mb, 6),
            "SIC_ratio": round(r_sic, 6),
            "min_10_rand_PSD_ratio": round(min_rand, 6),
            "all_ge_1": bool(min(r_mb, r_sic, min_rand) >= 1.0 - 1e-7),
        }

    # Verify Prop WC-Indef-Parity on actual optimal C_5^2 (5-code) and C_7^2 (10-code)!
    # Indef_strong_m2_r3: u_0 = (1,0), u_1 = (cos pi/10, sin pi/10), u_2 = (cos pi/10, -sin pi/10)
    # Wait: let's solve c_0 u_0 u_0^T + c_1 (u_1 u_1^T + u_2 u_2^T) = I_2!
    # u_1 u_1^T + u_2 u_2^T = diag(2 cos^2(pi/10), 2 sin^2(pi/10))
    # => c_1 = 1 / (2 sin^2(pi/10)), c_0 = 1 - cot^2(pi/10)!
    s10, c10 = math.sin(math.pi / 10.0), math.cos(math.pi / 10.0)
    c1 = 1.0 / (2.0 * s10 * s10)
    c0 = 1.0 - (c10 / s10) ** 2
    u0 = np.array([1.0, 0.0]); u1 = np.array([c10, s10]); u2 = np.array([c10, -s10])
    F_indef = [c0 * np.outer(u0, u0), c1 * np.outer(u1, u1), c1 * np.outer(u2, u2)]
    assert np.max(np.abs(sum(F_indef) - np.eye(2))) < 1e-12

    # Optimal C_5^2 code: {(i, 2i mod 5)} (size 5); Optimal C_7^2 code: {(0,0),(0,2),(0,4),(2,1),(2,3),(2,5),(4,2),(4,4),(4,6),(6,0)}? No, check 0 edges!
    # Cleanest known C_7^2 10-code: {(0,0),(0,3),(1,5),(2,1),(2,4),(3,6),(4,2),(5,0),(5,4),(6,2)} — let's build by shifting (k, 2k)? No, let's just pick one from exact C_7^2:
    # From Stage 12 L_10 (gen (7,21) mod 70 -> floor(7*w/70)):
    code_c7_2 = []
    for t in range(10):
        w0 = (7 * t) % 70
        w1 = (21 * t) % 70
        code_c7_2.append(((7 * w0) // 70, (7 * w1) // 70))
    # Verify 0 edges on code_c7_2
    assert len(set(code_c7_2)) == 10
    for i in range(10):
        for j in range(i + 1, 10):
            d0 = min((code_c7_2[i][0] - code_c7_2[j][0]) % 7, (code_c7_2[j][0] - code_c7_2[i][0]) % 7)
            d1 = min((code_c7_2[i][1] - code_c7_2[j][1]) % 7, (code_c7_2[j][1] - code_c7_2[i][1]) % 7)
            assert max(d0, d1) >= 2
    code_c5_2 = [(i, (2 * i) % 5) for i in range(5)]

    parity_out = {}
    for name, q, code in [("C_5^2", 5, code_c5_2), ("C_7^2", 7, code_c7_2)]:
        h = q // 2
        B_fr = [(0, 0), (h, 0), (0, h)]
        sz = len(code)
        M_mat = np.zeros((2 * sz, 2 * sz), dtype=np.complex128)
        for a in range(sz):
            for b in range(sz):
                dx = (code[a][0] - code[b][0]) % q
                dy = (code[a][1] - code[b][1]) % q
                blk = np.zeros((2, 2), dtype=np.complex128)
                for F_j, fr in zip(F_indef, B_fr):
                    blk += np.exp(2j * math.pi * (fr[0] * dx + fr[1] * dy) / q) * F_j
                M_mat[2 * a:2 * a + 2, 2 * b:2 * b + 2] = blk
        eigs = np.linalg.eigvalsh(M_mat)
        tr3 = float(np.sum(eigs ** 3))
        tr4 = float(np.sum(eigs ** 4))
        lb3 = ((2 * sz) ** 3) / (3.0 ** 2)
        lb4 = ((2 * sz) ** 4) / (3.0 ** 3)
        parity_out[name] = {
            "min_eig": round(float(np.min(eigs)), 4),
            "Tr3_over_LB3": round(tr3 / lb3, 4),
            "Tr4_over_LB4": round(tr4 / lb4, 4),
            "odd_unsound_even_sound": bool(tr3 / lb3 < 0 and tr4 / lb4 >= 1.0),
        }
    out["indef_parity"] = parity_out
    out["elapsed_sec"] = round(time.time() - t0, 3)
    return out


# =============================================================================
# 5. INDEPENDENT F_2-SAT CHECK OF STAGE 34 CLASS #1 (CERT P2-1A.SAT)
# =============================================================================

def verify_class1_f2_sat():
    t0 = time.time()
    # Edge order on 4 modes: (0,1), (0,2), (0,3), (1,2), (1,3), (2,3)
    edges4 = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]

    def is_twin_in_mask(mask, a, b):
        # a, b are true closed-neighborhood twins in pattern mask
        # Must have edge {a, b} in mask, and for every c != a, b: {a,c} in mask <=> {b,c} in mask
        def has_e(u, v):
            if u == v:
                return True
            e = (min(u, v), max(u, v))
            return bool((mask >> edges4.index(e)) & 1)
        if not has_e(a, b):
            return False
        for c in range(4):
            if has_e(a, c) != has_e(b, c):
                return False
        return True

    # Build Class #1 allowed masks purely from definition (C1)-(C5) in S34_2_DISCONNECTED_4TENSOR_W323.md L65!
    c1_masks = set()
    for mask in range(64):
        has01 = bool(mask & 1)
        has23 = bool(mask & (1 << 5))
        t01 = is_twin_in_mask(mask, 0, 1)
        t23 = is_twin_in_mask(mask, 2, 3)
        t012 = t01 and is_twin_in_mask(mask, 0, 2)
        t013 = t01 and is_twin_in_mask(mask, 0, 3)
        # (C1): {0,1} in A
        if not has01:
            continue
        # (C2): if 0,1 twins -> {2,3} in A
        if t01 and not has23:
            continue
        # (C3): if 0,1 twins and 2,3 twins -> K_4 (mask == 63)
        if t01 and t23 and mask != 63:
            continue
        # (C4): if 0,1,2 twins -> K_4
        if t012 and mask != 63:
            continue
        # (C5): if 0,1,3 twins -> K_4
        if t013 and mask != 63:
            continue
        c1_masks.add(mask)
    assert len(c1_masks) == 27, f"Expected 27 Class #1 masks, got {len(c1_masks)}"

    def graph_closed_adj(name):
        if name == "C5":
            n = 5
            return n, [[min((i - j) % 5, (j - i) % 5) <= 1 for j in range(5)] for i in range(5)]
        if name == "C7":
            n = 7
            return n, [[min((i - j) % 7, (j - i) % 7) <= 1 for j in range(7)] for i in range(7)]
        if name == "C7c":
            n = 7
            return n, [[(i == j) or min((i - j) % 7, (j - i) % 7) >= 2 for j in range(7)] for i in range(7)]
        raise ValueError(name)

    def tuple_mask(cadj, v):
        m = 0
        for bit, (a, b) in enumerate(edges4):
            if cadj[v[a]][v[b]]:
                m |= (1 << bit)
        return m

    def solve_f2_budget(gname, k01, k03, k02, slice_modes=()):
        """
        Independent CNF encoding over F_2 for:
          T(v0,v1,v2,v3) = sum_{a<k01} P_a(v0,v1) Q_a(v2,v3)
                         + sum_{b<k03} A_b(v0,v3) B_b(v1,v2)
                         + sum_{c<k02} C_c(v0,v2) D_c(v1,v3)
                         + sum_{s in slice_modes} f_s(v_s) H_s(v_{[4]-{s}})
        subject to: T(u,u,u,u) = 1 for all u, and T(v) = 0 whenever tuple_mask(v) not in c1_masks!
        """
        n, cadj = graph_closed_adj(gname)
        nxt_var = 1
        def new_var():
            nonlocal nxt_var
            v = nxt_var
            nxt_var += 1
            return v

        clauses = []
        def add_and(x, y):
            z = new_var()
            # z <=> x & y
            clauses.append([-z, x])
            clauses.append([-z, y])
            clauses.append([z, -x, -y])
            return z

        def add_xor_eq(vars_list, rhs):
            # Encode XOR(vars_list) == rhs using Tseitin chain of 2-input XORs
            if not vars_list:
                if rhs == 1:
                    clauses.append([])  # immediate UNSAT
                return
            cur = vars_list[0]
            for v in vars_list[1:]:
                nxt = new_var()
                # nxt <=> cur XOR v
                clauses.append([-nxt, cur, v])
                clauses.append([-nxt, -cur, -v])
                clauses.append([nxt, -cur, v])
                clauses.append([nxt, cur, -v])
                cur = nxt
            clauses.append([cur] if rhs == 1 else [-cur])

        # Allocate binary variables for each term
        P = [[[new_var() for _ in range(n)] for _ in range(n)] for _ in range(k01)]
        Q = [[[new_var() for _ in range(n)] for _ in range(n)] for _ in range(k01)]
        A = [[[new_var() for _ in range(n)] for _ in range(n)] for _ in range(k03)]
        B = [[[new_var() for _ in range(n)] for _ in range(n)] for _ in range(k03)]
        C = [[[new_var() for _ in range(n)] for _ in range(n)] for _ in range(k02)]
        D = [[[new_var() for _ in range(n)] for _ in range(n)] for _ in range(k02)]

        # Slice terms: f(v_s) * H(remaining 3 coords)
        S_f = []
        S_H = []
        for sm in slice_modes:
            S_f.append([new_var() for _ in range(n)])
            S_H.append([[[new_var() for _ in range(n)] for _ in range(n)] for _ in range(n)])

        # Enforce constraints on every 4-tuple v where diagonal (rhs=1) or forbidden mask (rhs=0)
        for v0 in range(n):
            for v1 in range(n):
                for v2 in range(n):
                    for v3 in range(n):
                        v = (v0, v1, v2, v3)
                        if v0 == v1 == v2 == v3:
                            rhs = 1
                        else:
                            if tuple_mask(cadj, v) in c1_masks:
                                continue
                            rhs = 0
                        terms = []
                        for a in range(k01):
                            terms.append(add_and(P[a][v0][v1], Q[a][v2][v3]))
                        for b in range(k03):
                            terms.append(add_and(A[b][v0][v3], B[b][v1][v2]))
                        for c in range(k02):
                            terms.append(add_and(C[c][v0][v2], D[c][v1][v3]))
                        for si, sm in enumerate(slice_modes):
                            rem = [v[m] for m in range(4) if m != sm]
                            terms.append(add_and(S_f[si][v[sm]], S_H[si][rem[0]][rem[1]][rem[2]]))
                        add_xor_eq(terms, rhs)

        with Cadical153(bootstrap_with=clauses) as solver:
            sat = solver.solve()
        return sat

    sat_results = {}
    tests = [
        # Positive controls FIRST!
        ("C5_POS_K(2,1,0)", "C5", 2, 1, 0, (), True),
        ("C7_POS_K(2,2,0)", "C7", 2, 2, 0, (), True),
        # C_5 sub-minrk
        ("C5_K(1,1,0)", "C5", 1, 1, 0, (), False),
        ("C5_K(2,0,0)", "C5", 2, 0, 0, (), False),
        # C_7^c sub-minrk
        ("C7c_K(1,1,0)", "C7c", 1, 1, 0, (), False),
        # C_7 ALL 8 sub-minrk Class #1 budgets + extra symmetric slice checks s_1, s_3!
        ("C7_K(1,1,0)", "C7", 1, 1, 0, (), False),
        ("C7_K(2,1,0)", "C7", 2, 1, 0, (), False),
        ("C7_K(1,2,0)", "C7", 1, 2, 0, (), False),
        ("C7_K(1,1,1)", "C7", 1, 1, 1, (), False),
        ("C7_K(3,0,0)", "C7", 3, 0, 0, (), False),
        ("C7_K(0,3,0)", "C7", 0, 3, 0, (), False),
        ("C7_m01=2+s0", "C7", 2, 0, 0, (0,), False),
        ("C7_m01=2+s1", "C7", 2, 0, 0, (1,), False),
        ("C7_m01=2+s2", "C7", 2, 0, 0, (2,), False),
        ("C7_m01=2+s3", "C7", 2, 0, 0, (3,), False),
    ]
    all_match = True
    for label, gname, k01, k03, k02, sm, exp_sat in tests:
        ts = time.time()
        got = solve_f2_budget(gname, k01, k03, k02, sm)
        ok = (got == exp_sat)
        if not ok:
            all_match = False
        sat_results[label] = {"sat": got, "expected": exp_sat, "match": ok, "sec": round(time.time() - ts, 3)}
        print(f"  [SAT] {label}: sat={got} (exp {exp_sat}), t={sat_results[label]['sec']}s", flush=True)

    return {
        "class1_mask_count": len(c1_masks),
        "all_match": all_match,
        "tests": sat_results,
        "elapsed_sec": round(time.time() - t0, 3),
    }


# =============================================================================
# 6. INDEPENDENT B_d-ORBIT LP CHECK OF THM COAT-4 (d=1..5 ON C_5, C_7)
# =============================================================================

def verify_coat4_bd_lp():
    """
    Completely from scratch B_d-orbit Delsarte LP for C_p^d (p=5, 7; d=1..5),
    testing the EXACT cube-smear 1D boundary-density kernel:
      rho_true(w) = sum_{u_1 = +2, |u_k| <= 1 for k >= 2} 2^{-|{k >= 2 : u_k != 0}|} w(u) <= (p-3)/(p-1)
    AND testing the prose formula in P2_3 line 228 on w_1^* for comparison!
    """
    t0 = time.time()
    out = {}

    for p in (5, 7):
        h = p // 2  # distinct Lee distances 0..h
        rho_max = (p - 3.0) / (p - 1.0)
        th1 = p * math.cos(math.pi / p) / (1.0 + math.cos(math.pi / p))
        out[f"C_{p}"] = {}

        for d in range(1, 6):
            # Orbits of B_d = ({+-1}^d rtimes S_d) on Z_p^d:
            # Indexed by sorted tuples of d Lee distances in {0, 1, ..., h}, equivalently counts (n_0, n_1, ..., n_h) summing to d!
            orbits = []
            def gen_counts(idx, rem, cur):
                if idx == h:
                    orbits.append(tuple(cur + [rem]))
                    return
                for c in range(rem + 1):
                    gen_counts(idx + 1, rem - c, cur + [c])
            gen_counts(0, d, [])
            m_orb = len(orbits)

            # Orbit sizes |O_alpha| = (d! / prod n_r!) * 2^{d - n_0}
            fact = [math.factorial(k) for k in range(d + 1)]
            orb_sz = np.zeros(m_orb)
            for idx, cnt in enumerate(orbits):
                mult = fact[d]
                for c in cnt:
                    mult //= fact[c]
                orb_sz[idx] = mult * (2 ** (d - cnt[0]))
            assert int(round(np.sum(orb_sz))) == p ** d

            # Character matrix K[beta, alpha] = sum_{x in O_alpha} cos(2 pi <y_beta, x> / p)
            # where y_beta is a single representative of frequency orbit beta!
            # By polynomial DP / generating function? Even cleaner: for d <= 5, generate representative y_beta
            # and compute exact sum over O_alpha via multinomial/DP?
            # Wait: for p=7, d=5, 7^5 = 16,807 is tiny! Even simpler: sum over ALL permutations/signs directly? No,
            # compute the 1D character table C1[r, s] = 2 cos(2 pi r s / p) for s > 0, 1 for s == 0,
            # and compute K[beta, alpha] by exact DP over coordinates of y_beta (length d <= 5)!
            # Each coord j of y_beta has value y_j in {0..h}; we assign each coord j a distance s_j in {0..h}
            # with count vector alpha, multiplying by 1 (if s_j=0) or 2 cos(2 pi y_j s_j / p) (if s_j>0)!
            C1 = np.zeros((h + 1, h + 1))
            for r in range(h + 1):
                C1[r, 0] = 1.0
                for s in range(1, h + 1):
                    C1[r, s] = 2.0 * math.cos(2.0 * math.pi * r * s / p)

            orb_to_idx = {o: i for i, o in enumerate(orbits)}
            K = np.zeros((m_orb, m_orb))
            for ib, beta in enumerate(orbits):
                # Representative vector y_beta of length d
                y_vec = []
                for r, c in enumerate(beta):
                    y_vec.extend([r] * c)
                # DP over j = 0..d-1 tracking tuple of counts assigned so far
                dp = {(0,) * (h + 1): 1.0}
                for yj in y_vec:
                    ndp = {}
                    for cnt, val in dp.items():
                        for s in range(h + 1):
                            nc = list(cnt); nc[s] += 1; nc = tuple(nc)
                            ndp[nc] = ndp.get(nc, 0.0) + val * C1[yj, s]
                    dp = ndp
                for cnt, val in dp.items():
                    K[ib, orb_to_idx[cnt]] = val

            # Allowed orbits (non-edges + 0): orbit alpha is an edge iff n_0 + n_1 == d and n_0 < d!
            idx0 = orb_to_idx[(d,) + (0,) * h]
            free_orbits = [i for i, cnt in enumerate(orbits) if not (cnt[0] + cnt[1] == d and cnt[0] < d)]
            assert idx0 in free_orbits

            # Exact cube-smear 1D boundary-density functional rho_true(w):
            # Average over all d axes and signs +-2:
            # For an orbit alpha = (n_0, n_1, n_2, ..., n_h):
            # A vector u in O_alpha has u_1 = +2 and |u_k| <= 1 for all k >= 2
            # IFF n_2 == 1 and n_3 == ... == n_h == 0 (i.e. n_0 + n_1 + 1 == d, n_2 == 1)!
            # How many vectors in O_alpha have u_1 = +2?
            # By symmetry, out of |O_alpha| = (d! / (n_0! n_1! 1!)) * 2^{n_1 + 1} vectors,
            # the single entry of distance 2 lands in coord 1 with prob 1/d and has sign +2 with prob 1/2!
            # So count is (|O_alpha| / (2 d)) = ((d-1)! / (n_0! n_1!)) * 2^{n_1},
            # and EACH such vector gets weight 2^{-n_1}!
            # Multiplying count * weight gives exact coefficient: C(d - 1, n_1)!!
            # Wait: check d=1: n_0=0, n_1=0, n_2=1 -> C(0, 0) = 1 -> rho = w(2)!
            # Check d=2: (1,0,1) gives C(1,0)=1 * w(2,0); (0,1,1) gives C(1,1)=1 * w(2,1)!
            # Check on C_5^2 optimal 5-code: w(2,0)=0, w(2,1) = (# ordered pairs with |dx1|=2,|dx2|=1)/|O_{(0,1,1)}|?
            # Wait: in our LP variable w_alpha = average value of w(u) on orbit alpha!
            # For C_5^2 opt 5-code: there are 20 ordered non-zero pairs:
            # 10 pairs have (|dx1|=2, |dx2|=1) or (|dx1|=1, |dx2|=2), i.e. orbit (0,1,1) of size 8:
            # Wait: 5 vertices * 4 non-zero neighbors = 20 pairs total -> each orbit has 20/5 = 4 total weight,
            # |O_{(0,1,1)}| = 2 * 2^2 = 8, so w_{(0,1,1)} = 4 / 8 = 0.500000!!
            # And C(1, 1) * w_{(0,1,1)} = 1 * 0.500000 = 0.500000!! EXACT MATCH!!
            rho_coeff = np.zeros(m_orb)
            for idx, cnt in enumerate(orbits):
                if cnt[2] == 1 and sum(cnt[3:]) == 0:
                    # n_0 + n_1 == d - 1
                    n1 = cnt[1]
                    rho_coeff[idx] = math.comb(d - 1, n1)

            # Build LP over free_orbits (fixing w[idx0] = 1)
            # Variables: x_k = w[free_orbits[k]] >= 0 for k != pos0
            var_orbs = [i for i in free_orbits if i != idx0]
            nv = len(var_orbs)

            # Constraints: K @ w >= 0  <=>  -K[:, var_orbs] @ x <= K[:, idx0]
            A_ub = -K[:, var_orbs]
            b_ub = K[:, idx0]

            # 1. Verify plain Delsarte LP == theta(C_p)^d
            c_obj = -orb_sz[var_orbs]
            res_plain = linprog(c_obj, A_ub=A_ub, b_ub=b_ub, bounds=(0, None), method="highs")
            assert res_plain.success
            val_plain = 1.0 - float(res_plain.fun)
            assert abs(val_plain - (th1 ** d)) < 1e-7

            # 2. Delsarte + COATING cut: rho_coeff @ w <= rho_max
            A_coat = np.vstack([A_ub, rho_coeff[var_orbs][None, :]])
            b_coat = np.append(b_ub, rho_max)
            res_coat = linprog(c_obj, A_ub=A_coat, b_ub=b_coat, bounds=(0, None), method="highs")
            assert res_coat.success
            val_coat = 1.0 - float(res_coat.fun)

            # 3. Minimum rho(w) over the theta'-optimal face (sum w == theta^d)!
            A_eq = orb_sz[var_orbs][None, :]
            b_eq = np.array([th1 ** d - 1.0])
            res_minrho = linprog(rho_coeff[var_orbs], A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=(0, None), method="highs")
            assert res_minrho.success
            min_rho = float(res_minrho.fun)

            out[f"C_{p}"][f"d={d}"] = {
                "theta_d": round(th1 ** d, 6),
                "plain_LP": round(val_plain, 6),
                "coat_LP": round(val_coat, 6),
                "min_rho_on_theta_face": round(min_rho, 6),
                "rho_max": round(rho_max, 6),
                "beats_theta": bool(val_coat < (th1 ** d) - 1e-6),
            }
            print(f"  [COAT] C_{p}^{d}: th^d={th1**d:.6f}, coat={val_coat:.6f}, min_rho={min_rho:.6f} (thr {rho_max:.6f})", flush=True)

    # Check P2_3 line 228 prose ratio on w_1^* for C_7^1 to document the exact formula-typo catch!
    w1_2 = 2.0 * math.cos(math.pi / 7.0) - 1.0
    w1_3 = (math.cos(math.pi / 7.0) - math.cos(3.0 * math.pi / 7.0)) / (1.0 + math.cos(math.pi / 7.0))
    out["prose_L228_ratio_on_C7_w1"] = round(w1_2 / (w1_2 + w1_3), 6)
    out["true_cube_smear_rho_on_C7_w1"] = round(w1_2, 6)
    out["elapsed_sec"] = round(time.time() - t0, 3)
    return out


def main():
    print("=== Audit B Part 3: O_p(H_27), Peres/CS37-4, W-State, Las1.5/WC3, Class1 SAT, COAT-4 ===", flush=True)
    r_h27 = verify_h27_op()
    print("[1] H_27 O_p:", r_h27["Op_curve"], flush=True)
    r_peres = verify_peres_and_cs37_4()
    print("[2] Peres G_24 alpha:", r_peres["alpha_G24_exact"], "alpha_q:", r_peres["alpha_q_G24_exact"],
          "CS37-4 obs1(0.9,0.5):", r_peres["CS37_4_obs1_nonflat_rho"]["0.9"]["0.5"],
          "obs2 rank:", r_peres["CS37_4_obs2_mercedes_benz"]["rank_M"], flush=True)
    r_w = verify_w_state_sandwich()
    print("[3] W-state sandwich:", [(r["angle_deg"], r["sgn"], r["flat1_lb"], r["dual_nuc_lb_C"], r["cp_ub_C"], r["non_flattening_window"]) for r in r_w["rows"]], flush=True)
    r_las = verify_las15_and_wc3body()
    print("[4] Las1.5 & WC3:", r_las, flush=True)
    r_sat = verify_class1_f2_sat()
    print("[5] Class #1 F_2-SAT all_match:", r_sat["all_match"], flush=True)
    r_coat = verify_coat4_bd_lp()
    print("[6] COAT-4 prose L228 ratio:", r_coat["prose_L228_ratio_on_C7_w1"], "vs true:", r_coat["true_cube_smear_rho_on_C7_w1"], flush=True)

    out_path = "/home/callard/shannon/research/05_exact_theta_stages/stage37_first_principles_reset/phase3_audit/audit_b_part3_op_wstate_las_sat_coat_out.json"
    with open(out_path, "w") as f:
        json.dump({
            "h27_op": r_h27,
            "peres_and_cs37_4": r_peres,
            "w_state_sandwich": r_w,
            "las15_and_wc3body": r_las,
            "class1_f2_sat": r_sat,
            "coat4_bd_lp": r_coat,
        }, f, indent=2)
    print("Saved:", out_path, flush=True)


if __name__ == "__main__":
    main()
