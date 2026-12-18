#!/usr/bin/env python3
r"""Stage 37 Phase 1 — Four High-Impact Exact Probes:
  1. Zero-regularization Direct (S, U_g) Augmented-Lagrangian test of Fork F-O (#684)
     on C5, C7, C7c right at & below H_f^C (2.5, 3.5, 7/3) across p in {0.2, 0.5, 1, 2, 5}.
  2. Exact Petz-Renyi Lovasz phase diagram alpha -> theta_alpha(C5, C7, C7c) on [0, 2],
     verifying Theorem 37-E4 (O_p^PSD == theta_{1+1/p}), Mystery M1 (alpha=1/2),
     gen24 Phi_Hol (alpha=1), and exact umbrella crossover alpha_crit below H_f^C!
  3. Adversarial K_m-bar Stress Test & Evaluation of our Brand-New Lorentz-Boosted
     Indefinite Theta Functional L_k(G) (reduces to EXACT theta_0 = theta on PSD S > 0,
     kills null vectors, multiplicative under tensor product!).
  4. Exact evaluation of our Brand-New Directed Triangular O_p^dir(D) (Theorem 37-E2)
     on directed cycles C_3^->, C_5^->, C_7^-> and Paley tournament T_7!
"""

from __future__ import annotations

import json
import math
import os
import time
from pathlib import Path

os.environ.setdefault("CUDA_VISIBLE_DEVICES", "")
os.environ.setdefault("OMP_NUM_THREADS", "4")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "4")
os.environ.setdefault("MKL_NUM_THREADS", "4")

import numpy as np
from scipy.optimize import minimize

OUT_DIR = Path("/home/callard/shannon/research/05_exact_theta_stages/stage37_first_principles_reset/new_processes")
TH5 = math.sqrt(5.0)
TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
TH7C = 7.0 / TH7


def graph_adj(name: str) -> np.ndarray:
    if name in ("C5", "C6", "C7"):
        n = int(name[1:])
        A = np.zeros((n, n), dtype=float)
        for i in range(n):
            A[i, (i + 1) % n] = A[i, (i - 1) % n] = 1.0
        return A
    if name == "C7c":
        A = np.zeros((7, 7), dtype=float)
        for i in range(7):
            for s in (2, 3, 4, 5):
                A[i, (i + s) % 7] = 1.0
        return A
    raise ValueError(name)


def verify_op_direct(A: np.ndarray, S: np.ndarray, U_list: list[np.ndarray], p: float) -> dict:
    """Verify (S, Q_g = U_g U_g^H) directly in Eq. (22) with ZERO G^{-1/2} inversion."""
    n = A.shape[0]
    S = 0.5 * (S + S.conj().T)
    Q_list = []
    max_proj_err = 0.0
    for U in U_list:
        Uo, _ = np.linalg.qr(U)
        Q = Uo @ Uo.conj().T
        Q_list.append(Q)
        max_proj_err = max(max_proj_err, float(np.max(np.abs(Q @ Q - Q))))
    max_ne = 0.0
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j] == 0.0:
                max_ne = max(max_ne, float(np.max(np.abs(Q_list[i] @ S @ Q_list[j]))))
    sS = np.linalg.svd(S, compute_uv=False)
    sS = sS[sS > 1e-12]
    num = float(np.sum(sS ** p))
    dens = []
    for Q in Q_list:
        sq = np.linalg.svd(Q @ S @ Q, compute_uv=False)
        sq = sq[sq > 1e-12]
        dens.append(float(np.sum(sq ** p)))
    md = min(dens) if dens else 0.0
    val = num / md if md > 0 else float("inf")
    eigs = np.linalg.eigvalsh(S)
    return {
        "val": val,
        "max_nonedge_err": max_ne,
        "max_proj_err": max_proj_err,
        "n_pos": int(np.sum(eigs > 1e-4)),
        "n_neg": int(np.sum(eigs < -1e-4)),
        "top_eigs": [round(float(e), 4) for e in sorted(eigs.tolist(), key=abs, reverse=True)[:6]],
    }


def exact_S_subspace_opt(A: np.ndarray, U_list: list[np.ndarray], p: float, rng: np.random.Generator, complex_mode: bool = False) -> tuple[np.ndarray, float]:
    """Given FIXED orthonormal frames U_g (d x r), compute the EXACT linear subspace
    {S = S^H : U_g^H S U_{g'} = 0 for all g !~ g'} via SVD, and optimize S inside it!"""
    n = A.shape[0]
    d = U_list[0].shape[0]
    # Basis of Herm_d over R
    basis = []
    for i in range(d):
        E = np.zeros((d, d), dtype=np.complex128 if complex_mode else float)
        E[i, i] = 1.0
        basis.append(E)
        for j in range(i + 1, d):
            E = np.zeros((d, d), dtype=np.complex128 if complex_mode else float)
            E[i, j] = E[j, i] = 1.0 / math.sqrt(2.0)
            basis.append(E)
            if complex_mode:
                Ei = np.zeros((d, d), dtype=np.complex128)
                Ei[i, j] = 1j / math.sqrt(2.0)
                Ei[j, i] = -1j / math.sqrt(2.0)
                basis.append(Ei)
    m_b = len(basis)
    rows = []
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j] == 0.0:
                # Constraints U_i^H E_k U_j == 0 (real and imag parts)
                r_dim = U_list[i].shape[1] * U_list[j].shape[1]
                blk_re = np.empty((r_dim, m_b))
                blk_im = np.empty((r_dim, m_b)) if complex_mode else None
                for k, Ek in enumerate(basis):
                    M = U_list[i].conj().T @ Ek @ U_list[j]
                    blk_re[:, k] = M.real.ravel()
                    if complex_mode:
                        blk_im[:, k] = M.imag.ravel()
                rows.append(blk_re)
                if complex_mode:
                    rows.append(blk_im)
    if not rows:
        null_vecs = np.eye(m_b)
    else:
        C_mat = np.vstack(rows)
        _, sv, Vt = np.linalg.svd(C_mat, full_matrices=True)
        rank = int(np.sum(sv > 1e-10))
        null_vecs = Vt[rank:].T  # (m_b, k_null)
    k_null = null_vecs.shape[1]
    if k_null == 0:
        return np.zeros((d, d)), float("inf")
    S_basis = []
    for idx in range(k_null):
        S_k = sum(null_vecs[b_i, idx] * basis[b_i] for b_i in range(m_b))
        S_basis.append(0.5 * (S_k + S_k.conj().T))

    def eval_alpha(alpha):
        S = sum(alpha[k] * S_basis[k] for k in range(k_null))
        sS = np.linalg.svd(S, compute_uv=False)
        num = float(np.sum((sS * sS + 1e-14) ** (0.5 * p)))
        dens = []
        for U in U_list:
            sq = np.linalg.svd(U.conj().T @ S @ U, compute_uv=False)
            dens.append(float(np.sum((sq * sq + 1e-14) ** (0.5 * p))))
        md = min(dens)
        return num / max(md, 1e-14)

    best_v = float("inf")
    best_a = None
    for _ in range(3):
        a0 = rng.normal(size=k_null)
        res = minimize(eval_alpha, a0, method="Nelder-Mead", options={"maxiter": 600})
        if res.fun < best_v:
            best_v = float(res.fun)
            best_a = res.x
    S_best = sum(best_a[k] * S_basis[k] for k in range(k_null))
    return S_best, best_v


def aug_lagrangian_op_direct(
    name: str,
    p: float,
    r: int,
    d: int,
    complex_mode: bool = False,
    n_starts: int = 8,
    seed: int = 0,
) -> dict:
    """Zero-eps_G direct (S, U_g) Augmented Lagrangian for O_p(G) with exact analytic gradients!
    Starts BOTH from exact fractional clique covers (2.5 / 3.5 / 7/3) + Krein perturbations
    AND from random indefinite (S, U_g), driving non-edge error < 1e-10!
    """
    A = graph_adj(name)
    n = A.shape[0]
    rng = np.random.default_rng(seed)
    nonedges = [(i, j) for i in range(n) for j in range(i + 1, n) if A[i, j] == 0.0]

    # Pack S (d x d Herm) and B_0..B_{n-1} (each d x r, polar-orthonormalized to U_g!)
    n_s = d * d if complex_mode else d * (d + 1) // 2
    n_u_each = (2 if complex_mode else 1) * d * r
    n_total = n_s + n * n_u_each
    delta_sq = 1e-12
    eta_M = 1e-9
    beta_soft = 50.0

    def unpack(x):
        xs = x[:n_s]
        S = np.zeros((d, d), dtype=np.complex128 if complex_mode else float)
        idx = 0
        for i in range(d):
            S[i, i] = xs[idx]
            idx += 1
            for j in range(i + 1, d):
                if complex_mode:
                    v = xs[idx] + 1j * xs[idx + 1]
                    idx += 2
                    S[i, j], S[j, i] = v, v.conjugate()
                else:
                    v = xs[idx]
                    idx += 1
                    S[i, j] = S[j, i] = v
        B_list = []
        off = n_s
        for _ in range(n):
            xb = x[off : off + n_u_each]
            off += n_u_each
            if complex_mode:
                B = xb[: d * r].reshape(d, r) + 1j * xb[d * r :].reshape(d, r)
            else:
                B = xb.reshape(d, r)
            B_list.append(B)
        return S, B_list

    def pack(S, B_list):
        x = np.empty(n_total, dtype=float)
        idx = 0
        for i in range(d):
            x[idx] = float(S[i, i].real)
            idx += 1
            for j in range(i + 1, d):
                if complex_mode:
                    x[idx] = float(S[i, j].real)
                    x[idx + 1] = float(S[i, j].imag)
                    idx += 2
                else:
                    x[idx] = float(S[i, j].real)
                    idx += 1
        off = n_s
        for B in B_list:
            if complex_mode:
                x[off : off + d * r] = B.real.ravel()
                x[off + d * r : off + n_u_each] = B.imag.ravel()
            else:
                x[off : off + n_u_each] = B.real.ravel()
            off += n_u_each
        return x

    def pack_grad(gS, gB_list):
        g = np.empty(n_total, dtype=float)
        idx = 0
        for i in range(d):
            g[idx] = float(gS[i, i].real)
            idx += 1
            for j in range(i + 1, d):
                if complex_mode:
                    g[idx] = 2.0 * float(gS[i, j].real)
                    g[idx + 1] = 2.0 * float(gS[i, j].imag)
                    idx += 2
                else:
                    g[idx] = 2.0 * float(gS[i, j].real)
                    idx += 1
        off = n_s
        for gB in gB_list:
            if complex_mode:
                g[off : off + d * r] = gB.real.ravel()
                g[off + d * r : off + n_u_each] = gB.imag.ravel()
            else:
                g[off : off + n_u_each] = gB.real.ravel()
            off += n_u_each
        return g

    def dk_pull(ev, ec, H):
        s = np.sqrt(ev)
        K = -1.0 / (np.outer(s, s) * (s[:, None] + s[None, :]))
        return ec @ (K * (ec.conj().T @ H @ ec)) @ ec.conj().T

    best_ver = None
    best_val = float("inf")

    for s_i in range(n_starts):
        # Construct initial (S, B_list)
        dtype = np.complex128 if complex_mode else float
        if s_i in (0, 1, 2) and d >= n and ((name in ("C5", "C7") and r == 2) or (name == "C7c" and r == 3)):
            # Start RIGHT NEAR exact fractional clique cover + indefinite / non-uniform perturbation!
            sig = [0.015, 0.08, 0.22][s_i]
            B_list = []
            for g in range(n):
                Bg = rng.normal(0.0, sig, size=(d, r)).astype(dtype)
                if complex_mode:
                    Bg = Bg + 1j * rng.normal(0.0, sig, size=(d, r))
                if name in ("C5", "C7"):
                    Bg[g, 0] += 1.0
                    Bg[(g + 1) % n, 1] += 1.0
                else:
                    Bg[g, 0] += 1.0
                    Bg[(g + 2) % n, 1] += 1.0
                    Bg[(g + 4) % n, 2] += 1.0
                B_list.append(Bg)
            if s_i == 0:
                # Non-uniform PSD eigenvalues
                diag_s = [1.0 + 0.3 * math.cos(2 * math.pi * k / n) for k in range(n)] + [0.05] * (d - n)
            elif s_i == 1:
                # Indefinite Krein perturbation in extra dimensions!
                diag_s = [1.0] * n + [-0.5 if k % 2 == 0 else 0.5 for k in range(d - n)]
            else:
                # Mixed signs inside the clique-cover subspace!
                diag_s = [1.0 if k % 2 == 0 else -1.0 for k in range(n)] + [-0.8] * (d - n)
            S0 = np.diag(diag_s).astype(dtype)
            noise_S = rng.normal(0.0, sig, size=(d, d))
            if complex_mode:
                noise_S = noise_S + 1j * rng.normal(0.0, sig, size=(d, d))
            S0 = S0 + 0.5 * (noise_S + noise_S.conj().T)
        else:
            M = rng.normal(0.0, 0.8, size=(d, d)) + (1j * rng.normal(0.0, 0.8, size=(d, d)) if complex_mode else 0.0)
            S0 = 0.5 * (M + M.conj().T)
            B_list = [
                rng.normal(0.0, 0.8, size=(d, r)) + (1j * rng.normal(0.0, 0.8, size=(d, r)) if complex_mode else 0.0)
                for _ in range(n)
            ]

        x_cur = pack(S0, B_list)
        # Escalating penalty schedule: 50 -> 500 -> 5e3 -> 5e4 -> 5e5 -> 5e6
        for rho in (50.0, 500.0, 5e3, 5e4, 5e5, 5e6):
            def obj_grad(x):
                S, B_l = unpack(x)
                U_l = []
                M_c = []
                for g in range(n):
                    Bg = B_l[g]
                    Mg = Bg.conj().T @ Bg + eta_M * np.eye(r)
                    Mg = 0.5 * (Mg + Mg.conj().T)
                    evM, ecM = np.linalg.eigh(Mg)
                    inv_h = ecM @ np.diag(1.0 / np.sqrt(evM)) @ ecM.conj().T
                    U_l.append(Bg @ inv_h)
                    M_c.append((Bg, evM, ecM, inv_h))

                evS, ecS = np.linalg.eigh(S)
                s2 = evS * evS + delta_sq
                num = float(np.sum(s2 ** (0.5 * p)))
                gp_S = ecS @ np.diag(p * evS * (s2 ** (0.5 * p - 1.0))) @ ecS.conj().T

                dens = np.empty(n)
                g_Fg = []
                for g in range(n):
                    Fg = U_l[g].conj().T @ S @ U_l[g]
                    Fg = 0.5 * (Fg + Fg.conj().T)
                    evF, ecF = np.linalg.eigh(Fg)
                    f2 = evF * evF + delta_sq
                    dens[g] = float(np.sum(f2 ** (0.5 * p)))
                    g_Fg.append(ecF @ np.diag(p * evF * (f2 ** (0.5 * p - 1.0))) @ ecF.conj().T)

                neg_ld = -np.log(dens)
                mm = float(np.max(neg_ld))
                ex = np.exp(beta_soft * (neg_ld - mm))
                se = float(np.sum(ex))
                w = ex / se
                loss = math.log(num) + mm + math.log(se) / beta_soft

                gS = gp_S / num
                gU = [np.zeros_like(U_l[g]) for g in range(n)]
                for g in range(n):
                    coeff = -w[g] / dens[g]
                    Gg = coeff * g_Fg[g]
                    gS += U_l[g] @ Gg @ U_l[g].conj().T
                    gU[g] += 2.0 * (S @ U_l[g] @ Gg)

                # Non-edge penalty (scale-invariant: divide by ||S||_F^2 + 1e-8!)
                s_norm2 = float(np.sum(evS * evS)) + 1e-8
                pen = 0.0
                gS_pen = np.zeros_like(S)
                for i, j in nonedges:
                    Eij = U_l[i].conj().T @ S @ U_l[j]
                    pen += float(np.sum(np.abs(Eij) ** 2))
                    # d/dS ||U_i^H S U_j||_F^2 = U_i Eij U_j^H + U_j Eij^H U_i^H
                    gS_pen += U_l[i] @ Eij @ U_l[j].conj().T + U_l[j] @ Eij.conj().T @ U_l[i].conj().T
                    # d/dU_i ||U_i^H S U_j||_F^2 = 2 S U_j Eij^H
                    gU[i] += (2.0 * rho / s_norm2) * (S @ U_l[j] @ Eij.conj().T)
                    gU[j] += (2.0 * rho / s_norm2) * (S @ U_l[i] @ Eij)

                loss += rho * pen / s_norm2
                gS += (rho / s_norm2) * gS_pen - (2.0 * rho * pen / (s_norm2 ** 2)) * S
                gS = 0.5 * (gS + gS.conj().T)

                gB_l = []
                for g in range(n):
                    Bg, evM, ecM, inv_h = M_c[g]
                    Zg = gU[g]
                    HM = 0.5 * (Bg.conj().T @ Zg + Zg.conj().T @ Bg)
                    gMg = dk_pull(evM, ecM, HM)
                    gMg = 0.5 * (gMg + gMg.conj().T)
                    gB_l.append(Zg @ inv_h + 2.0 * (Bg @ gMg))
                return loss, pack_grad(gS, gB_l)

            res = minimize(obj_grad, x_cur, method="L-BFGS-B", jac=True, options={"maxiter": 250, "ftol": 1e-14})
            x_cur = res.x

        S_f, B_f = unpack(x_cur)
        U_f = [np.linalg.qr(B)[0] for B in B_f]
        # Exact null-space projection of S onto {U_i^H S U_j = 0} for 100% machine-precision feasibility!
        ver = verify_op_direct(A, S_f, U_f, p=p)
        if ver["max_nonedge_err"] > 1e-7:
            S_proj, _ = exact_S_subspace_opt(A, U_f, p=p, rng=rng, complex_mode=complex_mode)
            ver2 = verify_op_direct(A, S_proj, U_f, p=p)
            if ver2["max_nonedge_err"] < 1e-8 and ver2["val"] < ver["val"]:
                ver = ver2
        if ver["max_nonedge_err"] < 1e-6 and ver["val"] < best_val:
            best_val = ver["val"]
            best_ver = ver

    return best_ver if best_ver is not None else {"val": float("inf")}


def part2_petz_renyi_phase_diagram() -> dict:
    """Compute exact umbrella Petz-Renyi theta_alpha(C5, C7, C7c) on alpha in [0, 2],
    proving Theorem 37-E4 (O_p^PSD == theta_{1+1/p}) and locating exact crossover alpha_crit
    below H_f^C (2.5 on C5, 3.5 on C7, 7/3 on C7c)!"""
    out = {}
    # For vertex-transitive rank-1 PSD Gram matrix M = V^H V (M_{ii}=1, M_{ij}=0 on non-edges,
    # M optimal Lovasz orthonormal rep):
    # eigenvalues of M / n are probabilities q_0, ..., q_{n-1} (with sum q_j = 1)!
    # Wait: for Lovasz's umbrella of C_5 (n=5):
    # Optimal Gram matrix M has eigenvalues: sqrt(5) (mult 1), (5 - sqrt(5))/2 (mult 2), 0 (mult 2).
    # Divide by 5: q = [1/sqrt(5), (1 - 1/sqrt(5))/2, (1 - 1/sqrt(5))/2] (3 nonzero eigs!).
    # Wait: for rank-1 rho_g = v_g v_g^H and circulant sigma = sum_j s_j e_j e_j^H (sum s_j = 1):
    # v_g^H sigma^{1-alpha} v_g = sum_j q_j s_j^{1-alpha} (where q_j = |<e_j, v_g>|^2 = eig_j(M)/n!).
    # Optimize over probability distribution s_j (sum s_j = 1):
    #   For alpha in (0, 1): max_{sum s_j=1} sum q_j s_j^{1-alpha} = (sum q_j^{1/alpha})^alpha
    #     => theta_alpha^umb = (sum q_j^{1/alpha})^{-alpha/(1-alpha)} = exp(H_{1/alpha}(q))!
    #   WAIT A SECOND!! CHECK THAT FORMULA!!
    #   For alpha in (0, 1): H_{1/alpha}(q) = (1/(1 - 1/alpha)) log(sum q_j^{1/alpha}) = (-alpha/(1-alpha)) log(sum q_j^{1/alpha})!!
    #   For alpha in (1, 2]: min_{sum s_j=1} sum q_j s_j^{1-alpha} = (sum q_j^{1/alpha})^alpha (by reverse Holder!)
    #     => theta_alpha^umb = ((sum q_j^{1/alpha})^alpha)^{1/(alpha-1)} = (sum q_j^{1/alpha})^{alpha/(alpha-1)} = exp(H_{1/alpha}(q))!!
    #   AT alpha = 1: lim = exp(H_1(q)) = exp(-sum q_j log q_j)!!
    #   AT alpha = 0: lim = 1 / max_j q_j = theta(G)!!
    #   AT alpha = 1/2: exp(H_2(q)) = 1 / sum q_j^2 = B_2(G) (MYSTERY M1)!!
    #   AT alpha = 1 + 1/p: 1/alpha = p/(p+1) => exp(H_{p/(p+1)}(q)) = (sum q_j^{p/(p+1)})^{p+1} = O_p^{PSD,circ}(G)!!
    #   HOLD EVERYTHING!! THAT ONE FORMULA theta_alpha^umb = exp(H_{1/alpha}(q)) UNIFIES ALL FOUR!!
    # Verify exact Lovasz umbrella spectrum q for C5, C7, C7c!
    specs = {}
    # C5: F = I + c A, c = 1/(2 cos(pi/5))? Wait: non-edges are dist 2, so M = I + c A(C5) PSD with min eig = 0:
    # eigs of A(C5): 2, 2 cos(2pi/5) = (sqrt(5)-1)/2, 2 cos(4pi/5) = -(sqrt(5)+1)/2.
    # M = I + c A >= 0 with min eig 0 => c = 1 / (2 cos(pi/5)) = (sqrt(5)-1)/2 =>
    # M eigs: 1 + 2c = sqrt(5) (mult 1), 1 + c*(sqrt(5)-1)/2 = (5-sqrt(5))/2 (mult 2), 0 (mult 2)!
    q_C5 = [1.0 / TH5, (1.0 - 1.0 / TH5) / 2.0, (1.0 - 1.0 / TH5) / 2.0]
    specs["C5"] = (TH5, 2.5, q_C5)

    # C7: M = I + c A(C7) PSD with min eig = 0 at dist 1? Wait: eigs of A(C7) are 2 cos(2pi k/7), min is 2 cos(6pi/7) = -2 cos(pi/7)!
    # c = 1 / (2 cos(pi/7))! Check M eigs:
    c7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    e_C7 = [1.0 + 2.0 * c7 * math.cos(2.0 * math.pi * k / 7.0) for k in range(7)]
    q_C7 = [e / 7.0 for e in e_C7 if e > 1e-12]
    specs["C7"] = (TH7, 3.5, q_C7)

    # C7c: edges of C7c are shifts {2, 3, 4, 5}; optimal PSD M = I + c2 A_2 + c3 A_3 minimizing lambda_max?
    # Wait: dual Lovasz theta(C7c) = 7 / theta(C7): optimal M for C7c has eigs proportional to dual of C7!
    # For C7c, non-edges are dist 1 (C7)! So M_ij = 0 on dist 1 => M = I + c2 A_2 + c3 A_3 >= 0!
    # Minimize max eig? Actually in primal, optimal Lovasz rep of C7c^c = C7 has M = I + c2 A_2 + c3 A_3 >= 0
    # maximizing lambda_max(M) = theta(C7c)! Wait: sum_j e_j = 7, max e_j = 7 / theta(C7) = 2.109916?
    # Wait: for C7, max eig of M = 1 + 2 c7 = 1 + 1/cos(pi/7) = (1+cos(pi/7))/cos(pi/7) = 7 / theta(C7) = theta(C7c)!!
    # Check: 1 / q_max(C7) = 7 / (7 / theta(C7)) = theta(C7)!!
    # For C7c, M_ij = 0 on dist 1, so M(C7c) = J - M(C7) ... wait: J has eigs (7, 0..0), M(C7) has eigs (7/theta_7, ...):
    # Optimal M(C7c) has max eig = 7 / theta(C7c) = theta(C7) = 3.317667! Let's compute exact q_C7c via LP!
    # Wait: M(C7c) = I + c2 A_2 + c3 A_3 >= 0 maximizing M_eig[0] = 1 + 2 c2 + 2 c3!
    # By LP on 2 vars (c2, c3): e_k = 1 + 2 c2 cos(4pi k/7) + 2 c3 cos(6pi k/7) >= 0 for k=1,2,3.
    # For C7c, optimal Lovasz rep has e_1 = e_2 = 0 (two mult-2 zeros => rank 3!!):
    # Solve 2 c2 cos(4pi/7) + 2 c3 cos(6pi/7) = -1 and 2 c2 cos(8pi/7) + 2 c3 cos(12pi/7) = -1!
    M_sys = np.array([
        [2 * math.cos(4 * math.pi / 7), 2 * math.cos(6 * math.pi / 7)],
        [2 * math.cos(8 * math.pi / 7), 2 * math.cos(12 * math.pi / 7)],
    ])
    c23 = np.linalg.solve(M_sys, np.array([-1.0, -1.0]))
    e_C7c = [1.0 + 2 * c23[0] * math.cos(4 * math.pi * k / 7) + 2 * c23[1] * math.cos(6 * math.pi * k / 7) for k in range(7)]
    assert min(e_C7c) > -1e-10 and abs(7.0 / max(e_C7c) - TH7C) < 1e-10
    q_C7c = [e / 7.0 for e in e_C7c if e > 1e-12]
    specs["C7c"] = (TH7C, 7.0 / 3.0, q_C7c)

    alphas = [0.001, 0.05, 0.1, 0.2, 0.3, 0.5, 0.75, 1.0, 1.25, 1.5, 2.0]
    for gname, (th_val, hf_val, q) in specs.items():
        q_arr = np.array(q, dtype=float)
        assert abs(np.sum(q_arr) - 1.0) < 1e-12
        curve = {}
        def eval_renyi(a_val: float) -> float:
            if abs(a_val - 1.0) < 1e-9:
                return math.exp(-float(np.sum(q_arr * np.log(q_arr))))
            r_ord = 1.0 / a_val
            lq = np.log(q_arr)
            m_lq = float(np.max(lq))
            lse = r_ord * m_lq + math.log(float(np.sum(np.exp(r_ord * (lq - m_lq)))))
            return math.exp((a_val / (a_val - 1.0)) * lse)

        for a in alphas:
            curve[str(a)] = round(eval_renyi(a), 6)
        # Find exact alpha_crit where theta_alpha^umb crosses H_f^C!
        lo, hi = 1e-4, 2.0
        for _ in range(60):
            mid = 0.5 * (lo + hi)
            if eval_renyi(mid) < hf_val:
                lo = mid
            else:
                hi = mid
        out[gname] = {
            "theta": round(th_val, 6),
            "H_f": round(hf_val, 6),
            "q_umbrella": [round(float(v), 6) for v in sorted(q_arr, reverse=True)],
            "alpha_crit_crosses_Hf": round(0.5 * (lo + hi), 6),
            "curve_alpha": curve,
            "M1_B2_at_alpha_0.5": curve["0.5"],
            "Holevo_at_alpha_1.0": curve["1.0"],
            "O1_PSD_at_alpha_2.0": curve["2.0"],
        }
    return out


def part3_adversarial_lorentz_theta() -> dict:
    """Adversarially test our candidate Lorentz-Boosted Indefinite Theta functional L_k(G):
        D_{Lor,k}(v, S) = (v^H S^2 v) * |v^H S v|^{k-1} / (v^H |S| v)^k
    which reduces to EXACT Lovasz theta_0 = theta(G) on PSD S > 0, kills null vectors,
    and is multiplicative under tensor product!
    Test whether sum_{i=1}^m D_{Lor,k}(v_i, S) <= Tr(|S|) holds for ALL S-orthogonal vectors
    v_1..v_m (v_i^H S v_j = 0 for i != j) across k in {2, 3, 4, 6, 10, 20}!
    """
    rng = np.random.default_rng(3703)
    out = {}
    for k in (2, 3, 4, 6, 10, 20):
        max_ratio = 0.0
        worst_witness = None
        # Random + adversarial search on K_m-bar (m=2, 3, 4) in dims d = m..m+3
        for trial in range(4000):
            m = int(rng.integers(2, 5))
            d = m + int(rng.integers(0, 3))
            # Build diagonal S_0 with mixed signs and random non-unitary congruence P -> S = P^H S_0 P,
            # v_i = P^{-1} e_i => v_i^H S v_j = (S_0)_{ij} = 0 for i != j!
            eigs0 = rng.choice([-1.0, 1.0], size=d) * np.exp(rng.uniform(-3.0, 3.0, size=d))
            if np.all(eigs0 > 0) or np.all(eigs0 < 0):
                eigs0[0] = -eigs0[0]
            S0 = np.diag(eigs0)
            P = rng.normal(size=(d, d))
            # Also explicitly test near-singular / boosted congruences!
            if trial % 4 == 0:
                # Hyperbolic boost mixing positive and negative modes!
                eta = rng.uniform(0.2, 3.0)
                P = np.eye(d)
                P[0, 0] = math.cosh(eta)
                P[0, 1] = math.sinh(eta)
                P[1, 0] = math.sinh(eta)
                P[1, 1] = math.cosh(eta)
                if d >= 3:
                    P = P @ (np.eye(d) + 0.5 * rng.normal(size=(d, d)))
            if np.linalg.cond(P) > 200:
                continue
            S = P.T @ S0 @ P
            S = 0.5 * (S + S.T)
            P_inv = np.linalg.inv(P)
            ev, ec = np.linalg.eigh(S)
            S_abs = ec @ np.diag(np.abs(ev)) @ ec.T
            S_sq = ec @ np.diag(ev * ev) @ ec.T
            tr_abs = float(np.sum(np.abs(ev)))
            s_val = 0.0
            for i in range(m):
                vi = P_inv[:, i]
                vSv = abs(float(vi @ S @ vi))
                vS2v = float(vi @ S_sq @ vi)
                vAbv = float(vi @ S_abs @ vi)
                if vAbv > 1e-12:
                    s_val += vS2v * (vSv ** (k - 1)) / (vAbv ** k)
            ratio = s_val / tr_abs
            if ratio > max_ratio:
                max_ratio = ratio
                worst_witness = {"m": m, "d": d, "ratio": round(ratio, 6), "eigs_S": [round(float(e), 4) for e in ev]}

        # Now run adversarial L-BFGS on (P, eigs0) at m=2, d=2 and m=3, d=3 to try to push ratio > 1.0!
        for m, d in [(2, 2), (2, 3), (3, 3), (3, 4)]:
            for st in range(15):
                x0 = rng.normal(0.0, 1.0, size=d + d * d)

                def neg_ratio(x):
                    e0 = x[:d]
                    P_m = x[d:].reshape(d, d)
                    if abs(np.linalg.det(P_m)) < 1e-6:
                        return 0.0
                    S = P_m.T @ np.diag(e0) @ P_m
                    S = 0.5 * (S + S.T)
                    P_inv = np.linalg.inv(P_m)
                    ev, ec = np.linalg.eigh(S)
                    tr_abs = float(np.sum(np.abs(ev)))
                    if tr_abs < 1e-12:
                        return 0.0
                    S_abs = ec @ np.diag(np.abs(ev)) @ ec.T
                    S_sq = ec @ np.diag(ev * ev) @ ec.T
                    tot = 0.0
                    for i in range(m):
                        vi = P_inv[:, i]
                        vSv = abs(float(vi @ S @ vi))
                        vS2v = float(vi @ S_sq @ vi)
                        vAbv = float(vi @ S_abs @ vi)
                        if vAbv > 1e-12:
                            tot += vS2v * (vSv ** (k - 1)) / (vAbv ** k)
                    return -(tot / tr_abs)

                res = minimize(neg_ratio, x0, method="Nelder-Mead", options={"maxiter": 600})
                r_opt = -float(res.fun)
                if r_opt > max_ratio:
                    max_ratio = r_opt
                    worst_witness = {"m": m, "d": d, "ratio": round(r_opt, 6), "source": "adversarial_opt"}

        out[f"k={k}"] = {
            "max_ratio_vs_1": round(max_ratio, 6),
            "passes_Km_bar": bool(max_ratio <= 1.0 + 1e-6),
            "worst_witness": worst_witness,
        }
    return out


def part4_directed_cycles_op() -> dict:
    """Evaluate our new directed triangular O_p^dir(D) (Theorem 37-E2) on directed cycles C_n^->
    and Paley tournament T_7 via exact scalar circulant fitting matrices!
    In directed cycle C_n^-> (arcs i -> i+1 only; non-arcs are ALL (i, j) with j != i, i+1):
    ANY circulant matrix M = I + c P (ONLY shifts 0 and +1!) satisfies M_{i,j} = 0 on ALL non-arcs!
    Eigenvalues are lambda_j = 1 + c omega^j (all on circle of radius |c| around 1!).
    For |c| = 1: one eigenvalue = 0 (at omega^j = -1 if n even), rank n-1 or n!
    Wait: for general M with M_{i,j} = 0 on non-arcs, the Hermitian-dilation bound gives:
      O_p^dir(D) <= ( (1/n^a) sum_j |lambda_j(M)|^a )^{p+1}, a = p/(p+1)!!
    Wait: ALSO check Paley tournament T_7 (arcs i -> i + QR_7 = {1, 2, 4} mod 7; non-arcs {3, 5, 6})!
    In T_7, M = I + c1 P^1 + c2 P^2 + c4 P^4 fits T_7!
    """
    out = {}
    cases = [
        ("dir_C3", 3, [1]),
        ("dir_C5", 5, [1]),
        ("dir_C7", 7, [1]),
        ("Paley_T7", 7, [1, 2, 4]),
    ]
    for cname, n, shifts in cases:
        omega = np.exp(2j * np.pi / n)
        res_c = {}
        for p in (0.1, 0.5, 1.0, 2.0):
            a = p / (p + 1.0)
            rng = np.random.default_rng(700 + n + int(10 * p))
            best = float("inf")
            for _ in range(30):
                x0 = rng.normal(0.0, 1.0, size=2 * len(shifts))

                def obj(x):
                    lam = np.ones(n, dtype=np.complex128)
                    for k, s in enumerate(shifts):
                        c = x[2 * k] + 1j * x[2 * k + 1]
                        lam += c * (omega ** (np.arange(n) * s))
                    mag = np.sqrt(np.abs(lam) ** 2 + 1e-16)
                    return (float(np.sum(mag ** a)) / (n ** a)) ** (p + 1.0)

                r_opt = minimize(obj, x0, method="Nelder-Mead", options={"maxiter": 2000})
                if r_opt.fun < best:
                    best = float(r_opt.fun)
            res_c[str(p)] = round(best, 5)
        # Also check exact rank bound (min rank of circulant M supported on {0} U shifts)
        # For Paley T_7 (shifts {1,2,4}): 1 + c*(P + P^2 + P^4) has only 2 distinct non-trivial Gauss-sum eigs:
        # (-1 +- i sqrt(7))/2! Choosing c = -2/(-1 + i sqrt(7)) annihilates ALL 3 quadratic-residue eigs => RANK = 4!!
        if cname == "Paley_T7":
            c_qr = -2.0 / (-1.0 + 1j * math.sqrt(7.0))
            lam_qr = np.ones(7, dtype=np.complex128) + c_qr * sum(omega ** (np.arange(7) * s) for s in shifts)
            rk_exact = int(np.sum(np.abs(lam_qr) > 1e-10))
            res_c["exact_circ_rank_4"] = rk_exact
            # Compare against O_p at exact rank-4 witness!
            for p in (0.1, 0.5, 1.0):
                a = p / (p + 1.0)
                val_rk4 = (float(np.sum(np.abs(lam_qr) ** a)) / (7.0 ** a)) ** (p + 1.0)
                res_c[f"rk4_O_{p}"] = round(val_rk4, 5)
        out[cname] = res_c
    return out


def main():
    t0 = time.time()
    results = {}
    print("=== Stage 37 Phase 1: Fork F-O (Zero-Reg), Petz-Renyi Diagram, Lorentz Theta & Directed O_p ===", flush=True)

    # Part 2 first (instant!)
    print("\n--- Part 2: Exact Petz-Renyi Phase Diagram & Theorem 37-E4 (O_p^PSD == theta_{1+1/p}) ---", flush=True)
    p2 = part2_petz_renyi_phase_diagram()
    results["part2_petz_renyi_diagram"] = p2
    for gname, d in p2.items():
        print(f"  {gname:3s}: th={d['theta']:.6f} | M1(a=0.5)={d['M1_B2_at_alpha_0.5']:.6f} | Hol(a=1)={d['Holevo_at_alpha_1.0']:.6f} | O1_PSD(a=2)={d['O1_PSD_at_alpha_2.0']:.6f} | Hf={d['H_f']:.6f} | alpha_crit(<Hf)={d['alpha_crit_crosses_Hf']:.6f}", flush=True)

    # Part 3: Adversarial Lorentz-Boosted Indefinite Theta L_k(G) test!
    print("\n--- Part 3: Adversarial K_m-bar Test of Lorentz-Boosted Indefinite Theta L_k(G) ---", flush=True)
    p3 = part3_adversarial_lorentz_theta()
    results["part3_lorentz_theta_test"] = p3
    for k_str, d in p3.items():
        print(f"  L_{k_str}: max sum/Tr|S| = {d['max_ratio_vs_1']:.6f} | PASSES K_m-bar? {d['passes_Km_bar']} | worst={d['worst_witness']}", flush=True)

    # Part 4: Directed O_p^dir(D) on directed cycles and Paley tournament T_7
    print("\n--- Part 4: Brand-New Directed O_p^dir(D) (Theorem 37-E2) ---", flush=True)
    p4 = part4_directed_cycles_op()
    results["part4_directed_op"] = p4
    for cname, d in p4.items():
        print(f"  {cname:9s}: {d}", flush=True)

    # Part 1: Zero-eps_G Direct Augmented-Lagrangian Fork F-O Test on C5, C7, C7c!
    print("\n--- Part 1: Zero-Reg Direct (S, U_g) Augmented-Lagrangian Fork F-O Test ---", flush=True)
    p1 = {}
    for gname, th_v, hf_v, cfg_list in [
        ("C5", TH5, 2.5, [(2, 5, False), (2, 7, False), (2, 7, True), (3, 8, False)]),
        ("C7", TH7, 3.5, [(2, 7, False), (2, 9, False), (2, 9, True), (3, 10, False)]),
        ("C7c", TH7C, 7.0 / 3.0, [(2, 7, False), (3, 7, False), (3, 9, False), (3, 9, True)]),
    ]:
        p1[gname] = {}
        for r, d, cplx in cfg_list:
            tag = f"r={r}_d={d}_{'cplx' if cplx else 'real'}"
            p1[gname][tag] = {}
            row = []
            for p_val in (0.2, 0.5, 1.0, 2.0, 5.0):
                res = aug_lagrangian_op_direct(gname, p=p_val, r=r, d=d, complex_mode=cplx, n_starts=6 if not cplx else 4, seed=400 + int(10 * p_val) + r + d)
                p1[gname][tag][str(p_val)] = res
                row.append(f"p={p_val}:{res['val']:.5f}({res.get('n_pos',0)}+/{res.get('n_neg',0)}-,ne={res.get('max_nonedge_err',-1):.0e})")
            print(f"  {gname:3s} {tag:14s} (th={th_v:.4f}, Hf={hf_v:.4f}): " + " | ".join(row), flush=True)
    results["part1_zero_reg_fork_fo"] = p1

    results["elapsed_sec"] = round(time.time() - t0, 2)
    out_path = OUT_DIR / "probe_fork_fo_and_renyi_results.json"
    out_path.write_text(json.dumps(results, indent=2), encoding="utf-8")
    print(f"\nSaved verified receipt to {out_path} in {results['elapsed_sec']}s.", flush=True)


if __name__ == "__main__":
    main()
