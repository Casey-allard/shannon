#!/usr/bin/env python3
r"""Stage 37 Phase 1 — Fast Analytic O_p(G) Sweep (Settling Fork F-O),
Brand-New Directed/Chiral O_p^dir(D) (Theorem 37-E2), Fraction-Graph Bridge
E_{p/q} -> C_7 (2404.16763 + 2510.16151), and Non-Monotone Spectrum Tests.

Runs in ~35s on <=4 CPU threads with zero warnings (-B -W error).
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

import cvxpy as cp
import numpy as np
from scipy.optimize import minimize

OUT_DIR = Path("/home/callard/shannon/research/05_exact_theta_stages/stage37_first_principles_reset/new_processes")
TH5 = math.sqrt(5.0)
TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
TH7C = 7.0 / TH7


def graph_adj(name: str) -> np.ndarray:
    """Return 0/1 symmetric adjacency matrix (0 on diagonal)."""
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
    if name == "C5_sq":
        A5 = graph_adj("C5")
        I5 = np.eye(5)
        return np.kron(A5 + I5, A5 + I5) - np.eye(25)
    if name.startswith("E_"):
        p_str, q_str = name[2:].split("_")
        p_n, q_n = int(p_str), int(q_str)
        A = np.zeros((p_n, p_n), dtype=float)
        for i in range(p_n):
            for j in range(p_n):
                if i != j and min((i - j) % p_n, (j - i) % p_n) < q_n:
                    A[i, j] = 1.0
        return A
    raise ValueError(f"Unknown graph: {name}")


def lovasz_theta_circulant(A: np.ndarray) -> float:
    """Exact Lovasz theta for a circulant graph via Hoffman/DFT LP! (O(n) instant!)"""
    # For circulant G = Cay(Z_n, S): theta(G) = max { sum_j x_j : x_0 = 1, x_s = 0 for s in S, DFT(x) >= 0 }
    # Actually primal SDP for circulant reduces to LP over n variables x_0..x_{n-1} (symmetric x_k = x_{n-k})!
    n = A.shape[0]
    row0 = A[0]
    x = cp.Variable(n)
    # Real DFT matrix (cosines since x is even)
    k = np.arange(n)
    C = np.cos(2.0 * np.pi * np.outer(k, k) / n)
    cons = [x[0] == 1.0, C @ x >= 0.0]
    for s in range(1, n):
        cons.append(x[s] == x[n - s])
        if row0[s] == 1.0:
            cons.append(x[s] == 0.0)
    prob = cp.Problem(cp.Maximize(cp.sum(x)), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-11, tol_gap_rel=1e-11, tol_feas=1e-11)
    return float(prob.value)


def verify_op_witness(A: np.ndarray, S: np.ndarray, Q_list: list[np.ndarray], p: float) -> dict:
    """Independently verify (S, (Q_g)) directly against Yinan Li Eq. (22) for ANY p > 0."""
    n = A.shape[0]
    S = 0.5 * (S + S.conj().T)
    max_proj_err = 0.0
    max_nonedge_err = 0.0
    for g in range(n):
        Qg = Q_list[g]
        max_proj_err = max(
            max_proj_err,
            float(np.max(np.abs(Qg @ Qg - Qg))),
            float(np.max(np.abs(Qg - Qg.conj().T))),
        )
    for g in range(n):
        for g2 in range(g + 1, n):
            if A[g, g2] == 0.0:
                max_nonedge_err = max(max_nonedge_err, float(np.max(np.abs(Q_list[g] @ S @ Q_list[g2]))))
    s_S = np.linalg.svd(S, compute_uv=False)
    s_S = s_S[s_S > 1e-12]
    num = float(np.sum(s_S ** p))
    denoms = []
    for g in range(n):
        sg = np.linalg.svd(Q_list[g] @ S @ Q_list[g], compute_uv=False)
        sg = sg[sg > 1e-12]
        denoms.append(float(np.sum(sg ** p)))
    min_den = min(denoms)
    val = num / min_den if min_den > 0 else float("inf")
    eigs = np.linalg.eigvalsh(S)
    return {
        "val": val,
        "max_proj_err": max_proj_err,
        "max_nonedge_err": max_nonedge_err,
        "n_pos": int(np.sum(eigs > 1e-4)),
        "n_neg": int(np.sum(eigs < -1e-4)),
        "top_eigs": [round(float(e), 5) for e in sorted(eigs.tolist(), key=abs, reverse=True)[:6]],
    }


def pair_FG_to_witness(G: np.ndarray, F: np.ndarray, block_sizes: list[int], tol: float = 1e-11):
    """Convert valid block-pencil (G >= 0, G_gg=I, F=F^*, ker(G) <= ker(F)) into explicit (S, Q_g)."""
    G = 0.5 * (G + G.conj().T)
    F = 0.5 * (F + F.conj().T)
    evals, evecs = np.linalg.eigh(G)
    keep = evals > tol
    W = (np.sqrt(evals[keep])[:, None]) * evecs[:, keep].conj().T
    inv_sqrt = (1.0 / np.sqrt(evals[keep]))[:, None]
    V = evecs[:, keep]
    S = (inv_sqrt * (V.conj().T @ F @ V)) * inv_sqrt.T
    S = 0.5 * (S + S.conj().T)
    Q_list = []
    offset = 0
    for dg in block_sizes:
        Ug = W[:, offset : offset + dg]
        Q_list.append(Ug @ Ug.conj().T)
        offset += dg
    return S, Q_list


def dk_inv_sqrt_pullback(G_evals: np.ndarray, G_evecs: np.ndarray, H: np.ndarray) -> np.ndarray:
    """Exact Daleckii-Krein pullback of Tr(H * d(G^{-1/2})) to gradient w.r.t. G."""
    s = np.sqrt(G_evals)
    K = -1.0 / (np.outer(s, s) * (s[:, None] + s[None, :]))
    H_rot = G_evecs.conj().T @ H @ G_evecs
    return G_evecs @ (K * H_rot) @ G_evecs.conj().T


def analytic_op_lbfgs(
    name: str,
    p: float,
    block_size: int = 1,
    d_ambient: int | None = None,
    complex_mode: bool = False,
    n_starts: int = 10,
    seed: int = 0,
    maxiter: int = 450,
    eps_G: float = 1e-6,
) -> dict:
    """Fast exact-analytic-gradient L-BFGS for O_p(G) across ALL p > 0 with structured + random starts."""
    A = graph_adj(name)
    n = A.shape[0]
    r = block_size
    D = n * r
    d = D if d_ambient is None else d_ambient
    rng = np.random.default_rng(seed)

    f_blocks = [(i, j) for i in range(n) for j in range(i, n) if i == j or A[i, j] == 1.0]

    def count_f():
        tot = 0
        for i, j in f_blocks:
            if i == j:
                tot += r * r if complex_mode else r * (r + 1) // 2
            else:
                tot += (2 if complex_mode else 1) * r * r
        return tot

    n_b = (2 if complex_mode else 1) * d * D
    n_f = count_f()
    eta_M = 1e-8
    delta_sq = 1e-10
    beta_soft = 50.0

    def unpack_BF(x: np.ndarray):
        xb, xf = x[:n_b], x[n_b:]
        if complex_mode:
            B = xb[: d * D].reshape(d, D) + 1j * xb[d * D :].reshape(d, D)
        else:
            B = xb.reshape(d, D)
        F = np.zeros((D, D), dtype=np.complex128 if complex_mode else float)
        idx = 0
        for i, j in f_blocks:
            si, sj = slice(i * r, (i + 1) * r), slice(j * r, (j + 1) * r)
            if i == j:
                blk = np.zeros((r, r), dtype=np.complex128 if complex_mode else float)
                for a in range(r):
                    blk[a, a] = xf[idx]
                    idx += 1
                    for b in range(a + 1, r):
                        if complex_mode:
                            v = xf[idx] + 1j * xf[idx + 1]
                            idx += 2
                            blk[a, b], blk[b, a] = v, v.conjugate()
                        else:
                            v = xf[idx]
                            idx += 1
                            blk[a, b] = blk[b, a] = v
                F[si, si] = blk
            else:
                if complex_mode:
                    blk = (xf[idx : idx + r * r] + 1j * xf[idx + r * r : idx + 2 * r * r]).reshape(r, r)
                    idx += 2 * r * r
                else:
                    blk = xf[idx : idx + r * r].reshape(r, r)
                    idx += r * r
                F[si, sj] = blk
                F[sj, si] = blk.conj().T
        return B, F

    def pack_F_to_vec(F0: np.ndarray) -> np.ndarray:
        xf = np.empty(n_f, dtype=float)
        idx = 0
        for i, j in f_blocks:
            si, sj = slice(i * r, (i + 1) * r), slice(j * r, (j + 1) * r)
            blk = F0[si, sj]
            if i == j:
                for a in range(r):
                    xf[idx] = float(blk[a, a].real)
                    idx += 1
                    for b in range(a + 1, r):
                        if complex_mode:
                            xf[idx] = float(blk[a, b].real)
                            xf[idx + 1] = float(blk[a, b].imag)
                            idx += 2
                        else:
                            xf[idx] = float(blk[a, b])
                            idx += 1
            else:
                if complex_mode:
                    xf[idx : idx + r * r] = blk.real.ravel()
                    xf[idx + r * r : idx + 2 * r * r] = blk.imag.ravel()
                    idx += 2 * r * r
                else:
                    xf[idx : idx + r * r] = blk.ravel()
                    idx += r * r
        return xf

    def pack_grad_BF(grad_B: np.ndarray, grad_F: np.ndarray) -> np.ndarray:
        g = np.empty(n_b + n_f, dtype=float)
        if complex_mode:
            g[: d * D] = grad_B.real.ravel()
            g[d * D : n_b] = grad_B.imag.ravel()
        else:
            g[:n_b] = grad_B.ravel()
        idx = n_b
        for i, j in f_blocks:
            si, sj = slice(i * r, (i + 1) * r), slice(j * r, (j + 1) * r)
            gf_ij = grad_F[si, sj]
            if i == j:
                for a in range(r):
                    g[idx] = float(gf_ij[a, a].real)
                    idx += 1
                    for b in range(a + 1, r):
                        if complex_mode:
                            g[idx] = 2.0 * float(gf_ij[a, b].real)
                            g[idx + 1] = 2.0 * float(gf_ij[a, b].imag)
                            idx += 2
                        else:
                            g[idx] = 2.0 * float(gf_ij[a, b])
                            idx += 1
            else:
                if complex_mode:
                    g[idx : idx + r * r] = 2.0 * gf_ij.real.ravel()
                    g[idx + r * r : idx + 2 * r * r] = 2.0 * gf_ij.imag.ravel()
                    idx += 2 * r * r
                else:
                    g[idx : idx + r * r] = 2.0 * gf_ij.ravel()
                    idx += r * r
        return g

    def val_and_grad(x: np.ndarray):
        B, F = unpack_BF(x)
        W = np.empty_like(B)
        M_cache = []
        for g in range(n):
            sl = slice(g * r, (g + 1) * r)
            Bg = B[:, sl]
            Mg = Bg.conj().T @ Bg + eta_M * np.eye(r)
            Mg = 0.5 * (Mg + Mg.conj().T)
            evM, ecM = np.linalg.eigh(Mg)
            inv_hM = ecM @ np.diag(1.0 / np.sqrt(evM)) @ ecM.conj().T
            W[:, sl] = Bg @ inv_hM
            M_cache.append((Bg, evM, ecM, inv_hM))

        G = W.conj().T @ W + eps_G * np.eye(D)
        G = 0.5 * (G + G.conj().T)
        evG, ecG = np.linalg.eigh(G)
        G_invh = ecG @ np.diag(1.0 / np.sqrt(evG)) @ ecG.conj().T
        S_mat = G_invh @ F @ G_invh
        S_mat = 0.5 * (S_mat + S_mat.conj().T)

        evS, ecS = np.linalg.eigh(S_mat)
        s2_d = evS * evS + delta_sq
        num = float(np.sum(s2_d ** (0.5 * p)))
        g_prime_S = ecS @ np.diag(p * evS * (s2_d ** (0.5 * p - 1.0))) @ ecS.conj().T

        denoms = np.empty(n, dtype=float)
        d_grads = []
        for g in range(n):
            sl = slice(g * r, (g + 1) * r)
            Fgg = F[sl, sl]
            evd, ecd = np.linalg.eigh(Fgg)
            d2_d = evd * evd + delta_sq
            denoms[g] = float(np.sum(d2_d ** (0.5 * p)))
            d_grads.append(ecd @ np.diag(p * evd * (d2_d ** (0.5 * p - 1.0))) @ ecd.conj().T)

        neg_log_d = -np.log(denoms)
        m_max = float(np.max(neg_log_d))
        exps = np.exp(beta_soft * (neg_log_d - m_max))
        sum_exps = float(np.sum(exps))
        weights = exps / sum_exps
        loss = math.log(num) + m_max + math.log(sum_exps) / beta_soft

        grad_S = g_prime_S / num
        grad_F = G_invh @ grad_S @ G_invh
        for g in range(n):
            sl = slice(g * r, (g + 1) * r)
            grad_F[sl, sl] -= (weights[g] / denoms[g]) * d_grads[g]
        grad_F = 0.5 * (grad_F + grad_F.conj().T)

        H_G = F @ G_invh @ grad_S + grad_S @ G_invh @ F
        H_G = 0.5 * (H_G + H_G.conj().T)
        grad_G = dk_inv_sqrt_pullback(evG, ecG, H_G)
        grad_G = 0.5 * (grad_G + grad_G.conj().T)
        grad_W = 2.0 * (W @ grad_G)

        grad_B = np.empty_like(B)
        for g in range(n):
            sl = slice(g * r, (g + 1) * r)
            Bg, evM, ecM, inv_hM = M_cache[g]
            Zg = grad_W[:, sl]
            H_M = 0.5 * (Bg.conj().T @ Zg + Zg.conj().T @ Bg)
            grad_Mg = dk_inv_sqrt_pullback(evM, ecM, H_M)
            grad_Mg = 0.5 * (grad_Mg + grad_Mg.conj().T)
            grad_B[:, sl] = Zg @ inv_hM + 2.0 * (Bg @ grad_Mg)

        return loss, pack_grad_BF(grad_B, grad_F)

    best_ver = None
    best_exact = float("inf")

    for s_i in range(n_starts):
        x0 = rng.normal(0.0, 0.7, size=n_b + n_f)
        # Structured warm starts on s_i in (0, 1, 2): exact fractional clique cover + indefinite/non-uniform perturbations!
        if s_i in (0, 1, 2) and d >= n:
            if name in ("C5", "C7") and r >= 2:
                sig_n = [0.02, 0.12, 0.30][s_i]
                B0 = rng.normal(0.0, sig_n, size=(d, D))
                if complex_mode:
                    B0 = B0 + 1j * rng.normal(0.0, sig_n, size=(d, D))
                for g in range(n):
                    B0[g, r * g] += 1.0
                    B0[(g + 1) % n, r * g + 1] += 1.0
                    if r >= 3:
                        # Extra basis vectors for rank 3/4 non-uniform spectrum perturbation
                        B0[n + (g % max(1, d - n)), r * g + 2] += 0.5
                if s_i == 0:
                    S_init = np.diag([1.0 + 0.25 * math.cos(2 * math.pi * k / n) for k in range(d)])
                elif s_i == 1:
                    # Indefinite Krein perturbation around clique cover!
                    S_init = np.diag([1.0 if k < n else -0.6 for k in range(d)])
                else:
                    S_init = np.diag([((-1.0) ** k) * (1.0 + 0.3 * (k % 3)) for k in range(d)])
                F0 = B0.conj().T @ S_init @ B0
                if complex_mode:
                    x0[: d * D] = B0.real.ravel()
                    x0[d * D : n_b] = B0.imag.ravel()
                else:
                    x0[:n_b] = B0.ravel()
                x0[n_b:] = pack_F_to_vec(F0)
            elif name == "C7c" and r >= 3:
                sig_n = [0.02, 0.12, 0.30][s_i]
                B0 = rng.normal(0.0, sig_n, size=(d, D))
                if complex_mode:
                    B0 = B0 + 1j * rng.normal(0.0, sig_n, size=(d, D))
                for g in range(n):
                    B0[g, r * g] += 1.0
                    B0[(g + 2) % n, r * g + 1] += 1.0
                    B0[(g + 4) % n, r * g + 2] += 1.0
                if s_i == 0:
                    S_init = np.diag([1.0 + 0.2 * math.cos(2 * math.pi * k / 7) for k in range(d)])
                elif s_i == 1:
                    S_init = np.diag([1.0 if k < 7 else -0.7 for k in range(d)])
                else:
                    S_init = np.diag([((-1.0) ** k) * (1.0 + 0.3 * (k % 3)) for k in range(d)])
                F0 = B0.conj().T @ S_init @ B0
                if complex_mode:
                    x0[: d * D] = B0.real.ravel()
                    x0[d * D : n_b] = B0.imag.ravel()
                else:
                    x0[:n_b] = B0.ravel()
                x0[n_b:] = pack_F_to_vec(F0)

        res = minimize(val_and_grad, x0, method="L-BFGS-B", jac=True, options={"maxiter": maxiter, "ftol": 1e-13})
        B_opt, F_opt = unpack_BF(res.x)
        W_opt = np.empty_like(B_opt)
        for g in range(n):
            sl = slice(g * r, (g + 1) * r)
            Bg = B_opt[:, sl]
            Mg = Bg.conj().T @ Bg + eta_M * np.eye(r)
            evM, ecM = np.linalg.eigh(0.5 * (Mg + Mg.conj().T))
            W_opt[:, sl] = Bg @ (ecM @ np.diag(1.0 / np.sqrt(evM)) @ ecM.conj().T)
        G_opt = W_opt.conj().T @ W_opt + 1e-10 * np.eye(D)
        S_w, Q_w = pair_FG_to_witness(G_opt, F_opt, [r] * n, tol=1e-11)
        ver = verify_op_witness(A, S_w, Q_w, p=p)
        if ver["val"] < best_exact and ver["max_nonedge_err"] < 1e-7 and ver["max_proj_err"] < 1e-6:
            best_exact = ver["val"]
            best_ver = ver

    if best_ver is None:
        return {"val": float("inf")}
    return best_ver


def stress_test_directed_triangular_op(n_trials: int = 3000) -> dict:
    """Stress-test Theorem 37-E2: QR-QL Lower-Triangular Weak Log-Majorization!
    General NON-HERMITIAN M in C^{d x d} and pairs of NON-ORTHOGONAL projections (L_i, R_i)
    satisfying ONLY ONE-SIDED L_i M R_j = 0 for i < j (massive backward arcs L_i M R_j != 0 for i > j!).
    Verifies sigma(oplus L_i M R_i) <_wlog sigma(M) and sum ||L_i M R_i||_p^p <= ||M||_p^p for all p > 0!
    """
    rng = np.random.default_rng(3702)
    max_log_viol = -1e9
    max_p_viols = {str(p): -1e9 for p in (0.05, 0.2, 0.5, 1.0, 2.0)}
    max_backward_norm = 0.0
    max_L_overlap = 0.0
    max_R_overlap = 0.0
    tested = 0

    for _ in range(n_trials):
        m = int(rng.integers(2, 5))
        dims = [int(rng.integers(1, 3)) for _ in range(m)]
        d_sum = sum(dims)
        d = d_sum + int(rng.integers(0, 2))
        # Build block LOWER-triangular matrix M_tri (upper blocks strictly 0, lower blocks dense & large!)
        M_tri = np.zeros((d, d), dtype=np.complex128)
        offs = [0]
        for b in dims:
            offs.append(offs[-1] + b)
        for i in range(m):
            for j in range(i + 1):  # j <= i => LOWER triangular!
                scale = 1.0 if i == j else 2.5
                M_tri[offs[i] : offs[i + 1], offs[j] : offs[j + 1]] = scale * (
                    rng.normal(size=(dims[i], dims[j])) + 1j * rng.normal(size=(dims[i], dims[j]))
                )
        if d > d_sum:
            M_tri[d_sum:, :] = rng.normal(size=(d - d_sum, d)) + 1j * rng.normal(size=(d - d_sum, d))
            M_tri[:, d_sum:] = rng.normal(size=(d, d - d_sum)) + 1j * rng.normal(size=(d, d - d_sum))

        # Apply TWO independent non-unitary invertible basis changes P_L, P_R!
        # M = P_L^H M_tri P_R; U_i = P_L^{-1}[:, block i], V_i = P_R^{-1}[:, block i]
        # => U_i^H M V_j = (M_tri)_{ij} = 0 for ALL i < j, while != 0 for i > j, AND L_i L_j != 0, R_i R_j != 0!
        P_L = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))
        P_R = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))
        if np.linalg.cond(P_L) > 30 or np.linalg.cond(P_R) > 30:
            continue
        M = P_L.conj().T @ M_tri @ P_R
        P_L_inv = np.linalg.inv(P_L)
        P_R_inv = np.linalg.inv(P_R)

        L_list, R_list = [], []
        for i in range(m):
            Ui, _ = np.linalg.qr(P_L_inv[:, offs[i] : offs[i + 1]])
            Vi, _ = np.linalg.qr(P_R_inv[:, offs[i] : offs[i + 1]])
            L_list.append(Ui @ Ui.conj().T)
            R_list.append(Vi @ Vi.conj().T)

        # Verify L_i M R_j == 0 for i < j, and measure backward norms i > j
        fwd_err = 0.0
        for i in range(m):
            for j in range(m):
                if i < j:
                    fwd_err = max(fwd_err, float(np.max(np.abs(L_list[i] @ M @ R_list[j]))))
                    max_L_overlap = max(max_L_overlap, float(np.linalg.norm(L_list[i] @ L_list[j], 2)))
                    max_R_overlap = max(max_R_overlap, float(np.linalg.norm(R_list[i] @ R_list[j], 2)))
                elif i > j:
                    max_backward_norm = max(max_backward_norm, float(np.linalg.norm(L_list[i] @ M @ R_list[j], 2)))
        if fwd_err > 1e-9:
            continue

        tested += 1
        s_M = np.linalg.svd(M, compute_uv=False)
        s_M = s_M[s_M > 1e-11]
        comp = []
        for i in range(m):
            si = np.linalg.svd(L_list[i] @ M @ R_list[i], compute_uv=False)
            comp.extend(si[si > 1e-11].tolist())
        comp = np.sort(np.array(comp, dtype=float))[::-1]
        assert len(comp) <= len(s_M), f"Rank violation: {len(comp)} > {len(s_M)}"
        if len(comp) > 0:
            diff_log = np.cumsum(np.log(comp)) - np.cumsum(np.log(s_M[: len(comp)]))
            max_log_viol = max(max_log_viol, float(np.max(diff_log)))
        for p_str in max_p_viols:
            p = float(p_str)
            max_p_viols[p_str] = max(max_p_viols[p_str], float(np.sum(comp ** p) - np.sum(s_M ** p)))

    return {
        "tested_directed_families": tested,
        "max_L_overlap": round(max_L_overlap, 6),
        "max_R_overlap": round(max_R_overlap, 6),
        "max_backward_arc_norm": round(max_backward_norm, 4),
        "max_weak_log_maj_violation": max_log_viol,
        "max_schatten_p_violations": max_p_viols,
    }


def partC_fraction_graphs_and_adf() -> dict:
    """Evaluate E_{p/q} = C_p^{q-1} approaching C_7 (2404.16763) + Abiad-Dalfo-Fiol (2510.16151)
    ratio-type minor polynomial (Thm 3.1) and rank-type Shannon polynomial (Sec 4) + O_p(E_{p/q})."""
    out = {}
    pairs = [
        (10, 3),  # 3.3333 < 3.5
        (13, 4),  # 3.2500 < 3.5
        (17, 5),  # 3.4000 < 3.5
        (20, 6),  # 3.3333 < 3.5
        (7, 2),   # 3.5000 = C_7
        (22, 6),  # 3.6667 > 3.5
        (18, 5),  # 3.6000 > 3.5
        (15, 4),  # 3.7500 > 3.5
        (11, 3),  # 3.6667 > 3.5
    ]
    for p_n, q_n in pairs:
        k_pow = q_n - 1
        ename = f"E_{p_n}_{q_n}" if not (p_n == 7 and q_n == 2) else "C7"
        A = graph_adj(ename)
        th = lovasz_theta_circulant(A)
        # Abiad-Dalfo-Fiol (2510.16151) ratio-type minor polynomial on C_p^k (k = q-1):
        # Eigenvalues of C_p are lam_j = 2 cos(2*pi*j/p), j = 0..p-1.
        # Since C_p is symmetric circulant, a degree-k polynomial f(A) with f(lam_0) = max and min_j f(lam_j) = m
        # gives the EXACT LP: min { 1 + (p-1)*(-m)/(M-m) } = min { p * (-m) / (M - m) } ...
        # Specifically, by ADF Thm 3.1 / Fiol (2020): any polynomial f of deg <= k (so (f(A))_{uv} = 0 whenever dist(u,v) > k,
        # i.e. non-edges of C_p^k!) with f(lam_j) >= 0 for all j and f(lam_0) = ... wait:
        # In C_p^k, f(A) is a degree-k polynomial in A(C_p), so f(A) has entries ONLY at dist <= k (edges + diagonal of C_p^k!),
        # and diag(f(A)) is constant = (1/p) sum_j f(lam_j)!
        # WAIT A SECOND!! Notice: f(A) IS A CIRCULANT MATRIX SUPPORTED ON EDGES OF C_p^k = E_{p/q}!!
        # Therefore:
        # 1. Minimizing max_j f(lam_j) / ((1/p) sum f(lam_j)) s.t. f(lam_j) >= 0 (PSD f(A)!) gives the EXACT
        #    Lovasz / Hoffman-polynomial bound on C_p^k (which equals theta(E_{p/q}) iff the optimal dual Lovasz
        #    circulant matrix happens to be a polynomial in A(C_p) — i.e. ALWAYS for C_p^k since deg k spans
        #    ALL shifts s = 0..k!!).
        # 2. Minimizing rank(f(A)) = #{j : f(lam_j) != 0} over degree-k polynomials with (1/p) sum f(lam_j) != 0
        #    gives Abiad-Dalfo-Fiol's EXACT rank-type Shannon polynomial bound H^{poly}(C_p^k) (2510.16151 Sec 4)!!
        # Since C_p has floor(p/2)+1 distinct eigenvalues, a degree-k polynomial can annihilate at most k distinct eigenvalues!
        # Let's check exact minimum rank of a degree-k polynomial f(A) with trace != 0!
        # Distinct eigenvalues of C_p: lam_0 = 2 (mult 1), lam_r = 2 cos(2*pi*r/p) (mult 2) for r = 1..floor((p-1)/2),
        # and if p even, lam_{p/2} = -2 (mult 1).
        # Choosing k roots among the mult-2 eigenvalues annihilates 2k eigenvalues (if k <= floor((p-1)/2))!
        # So min rank(f(A)) = p - 2k = p - 2(q - 1) = p - 2q + 2! (Wait: check trace = sum f(lam_j) != 0!)
        # Check p=7, q=2 (k=1): p - 2q + 2 = 7 - 4 + 2 = 5! (F = I + c A annihilates one mult-2 pair -> rank 5!)
        # Check p=10, q=3 (k=2): 10 - 6 + 2 = 6; p=11, q=3 (k=2): 11 - 6 + 2 = 7; p=15, q=4 (k=3): 15 - 8 + 2 = 9!
        # Wait: what is the EXACT ADF ratio-type minor polynomial bound (minimizing p * max(0, -min f) / (f(lam_0) - min f)
        # or equivalently Lovasz theta on C_p^k)? For C_p^k, span{I, A, ..., A^k} = ALL symmetric circulants supported on
        # dist <= k, so ADF's minor-polynomial ratio bound EQUALS Lovasz theta(E_{p/q}) EXACTLY!
        # Verify numerically via LP over coefficients c_0, ..., c_k!
        lams = 2.0 * np.cos(2.0 * np.pi * np.arange(p_n) / p_n)
        V = np.vstack([lams ** t for t in range(k_pow + 1)])  # (k+1) x p
        c = cp.Variable(k_pow + 1)
        f_vals = V.T @ c  # eigenvalues of f(A)
        # Dual Lovasz / ADF minor polynomial: min max_j f_vals[j] s.t. (1/p) sum f_vals = 1, f_vals >= 0?
        # Wait: for PSD M = f(A) with M_{ii} = 1 and M_{uv} = 0 on non-edges, Lovasz dual is:
        # theta(G) = min { lambda_max(M) : M_{ii} = 1, M_{uv} = 0 on non-edges }?
        # NO! For G, Lovasz theta(G) = min { lambda_max(M) : M_{ii} = 1, M_{uv} = 1 on NON-EDGES } (so J - M = 0 on non-edges!).
        # For C_p^k, M = J - f(A) has M_{uv} = 1 on non-edges (dist > k) and M_{ii} = 1 iff f(A)_{ii} = 0!
        # Wait: M_{ii} = 1 - (1/p) sum f_vals = 1 => sum f_vals = 0!
        # Eigenvalues of J - f(A) are: (p - f(lam_0)) at j=0, and (-f(lam_j)) for j=1..p-1!
        # Minimize t s.t. p - f(lam_0) <= t, -f(lam_j) <= t (j>=1), sum_j f(lam_j) == 0!
        t_var = cp.Variable()
        cons_adf = [cp.sum(f_vals) == 0.0, p_n - f_vals[0] <= t_var]
        for j in range(1, p_n):
            cons_adf.append(-f_vals[j] <= t_var)
        prob_adf = cp.Problem(cp.Minimize(t_var), cons_adf)
        prob_adf.solve(solver=cp.CLARABEL, tol_gap_abs=1e-11, tol_gap_rel=1e-11, tol_feas=1e-11)
        adf_minor = float(prob_adf.value)

        # ADF rank-type Shannon polynomial (2510.16151 Sec 4): min rank(f(A)) = p - 2(q - 1) (check trace != 0!)
        # Construct explicit f(x) = prod_{r=1}^{k} (x - lam_r) (annihilating 2k eigenvalues), check sum f(lam_j) != 0!
        roots = [2.0 * math.cos(2.0 * math.pi * r_idx / p_n) for r_idx in range(1, k_pow + 1)]
        f_shannon = np.ones(p_n)
        for rt in roots:
            f_shannon *= (lams - rt)
        tr_sh = float(np.sum(f_shannon))
        shannon_poly_rank = int(np.sum(np.abs(f_shannon) > 1e-10)) if abs(tr_sh) > 1e-9 else p_n

        # Scalar circulant O_p(E_{p/q}) from f_shannon (normalized so mean = 1) for p_exp = 0.2, 0.5, 1.0
        f_norm = f_shannon / (tr_sh / p_n)
        op_from_adf = {}
        for p_exp in (0.1, 0.5, 1.0):
            a = p_exp / (p_exp + 1.0)
            op_from_adf[str(p_exp)] = float((np.sum(np.abs(f_norm) ** a) / (p_n ** a)) ** (p_exp + 1.0))

        out[ename] = {
            "p_over_q": round(p_n / q_n, 6),
            "theta": round(th, 6),
            "adf_minor_poly": round(adf_minor, 6),
            "adf_minus_theta": round(adf_minor - th, 10),
            "adf_shannon_poly_rank": shannon_poly_rank,
            "H_f_upper": round(p_n / q_n, 6),
            "Op_from_ADF_poly": {k: round(v, 5) for k, v in op_from_adf.items()},
        }
    return out


def main():
    t0 = time.time()
    results = {}
    print("=== Stage 37 Phase 1: Fast Analytic O_p Sweep & Brand-New Processes ===", flush=True)

    # Part A: High-precision analytic-gradient O_p(G) sweep across p in (0, 15] and r in {1, 2, 3, 4}
    print("\n--- Part A: Analytic-Gradient O_p(G) Sweep (Settling Fork F-O of #684) ---", flush=True)
    partA = {}
    ps = [0.1, 0.25, 0.5, 1.0, 2.0, 5.0, 15.0]
    for gname, th_val, hf_val, specs in [
        ("C5", TH5, 2.5, [(1, 5, False), (2, 10, False), (2, 10, True), (3, 15, False), (4, 20, False)]),
        ("C7", TH7, 3.5, [(1, 7, False), (2, 14, False), (2, 14, True), (3, 21, False)]),
        ("C7c", TH7C, 7.0 / 3.0, [(1, 7, False), (2, 14, False), (3, 21, False), (3, 21, True)]),
    ]:
        partA[gname] = {}
        for r, d_amb, cplx in specs:
            tag = f"r={r}_d={d_amb}_{'cplx' if cplx else 'real'}"
            partA[gname][tag] = {}
            row = []
            for p_val in ps:
                n_st = 6 if (not cplx and r <= 3) else 4
                res = analytic_op_lbfgs(
                    gname, p=p_val, block_size=r, d_ambient=d_amb, complex_mode=cplx,
                    n_starts=n_st, seed=200 + int(100 * p_val) + r, maxiter=350, eps_G=1e-6,
                )
                partA[gname][tag][str(p_val)] = res
                row.append(f"p={p_val}:{res['val']:.5f}({res.get('n_pos',0)}+/{res.get('n_neg',0)}-)")
            print(f"  {gname:3s} {tag:15s} (th={th_val:.4f}, Hf={hf_val:.4f}): " + " | ".join(row), flush=True)
    results["partA_analytic_Op_sweep"] = partA

    # Part A2: Direct C_5^{box 2} r=1 test (25x25) to test if sqrt(O_p(C_5^2)) beats 2.5!
    print("\n--- Part A2: Direct C_5^{box 2} (25v, r=1) Test vs 2.5^2 = 6.25 ---", flush=True)
    partA2 = {}
    for p_val in (0.25, 0.5, 1.0, 2.0):
        res = analytic_op_lbfgs("C5_sq", p=p_val, block_size=1, d_ambient=25, complex_mode=False, n_starts=4, seed=900 + int(100 * p_val), maxiter=250)
        partA2[str(p_val)] = {"O_p_C5sq": res["val"], "sqrt_O_p": math.sqrt(res["val"]), "n_pos": res.get("n_pos"), "n_neg": res.get("n_neg")}
        print(f"  C5^2 r=1 p={p_val:4.2f}: O_p={res['val']:.5f}, sqrt={math.sqrt(res['val']):.5f} (vs Hf=2.5, th=2.2361) sig=({res.get('n_pos')}+/{res.get('n_neg')}-)", flush=True)
    results["partA2_C5_sq"] = partA2

    # Part B: Stress-test Brand-New Directed/Chiral Triangular O_p^dir(D) (Theorem 37-E2)
    print("\n--- Part B: Stress-Test Directed/Chiral Triangular O_p^dir (Theorem 37-E2, 3000 trials) ---", flush=True)
    partB = stress_test_directed_triangular_op(3000)
    results["partB_directed_triangular_Op"] = partB
    print(f"  Tested {partB['tested_directed_families']} one-sided non-Hermitian families (max ||L_i L_j||={partB['max_L_overlap']}, max ||R_i R_j||={partB['max_R_overlap']}, max backward arc={partB['max_backward_arc_norm']})", flush=True)
    print(f"  Max weak-log-maj violation = {partB['max_weak_log_maj_violation']:.3e}", flush=True)
    print(f"  Max Schatten-p violations  = { {k: f'{v:.2e}' for k, v in partB['max_schatten_p_violations'].items()} }", flush=True)

    # Part C: Fraction-graph E_{p/q} -> C_7 bridge + Abiad-Dalfo-Fiol (2510.16151)
    print("\n--- Part C: Fraction Graphs E_{p/q} -> C_7 + Abiad-Dalfo-Fiol (2510.16151) ---", flush=True)
    partC = partC_fraction_graphs_and_adf()
    results["partC_fraction_graphs_adf"] = partC
    for ename, d in partC.items():
        print(f"  {ename:6s} (p/q={d['p_over_q']:.4f}): theta={d['theta']:.6f} | ADF_minor={d['adf_minor_poly']:.6f} (diff={d['adf_minus_theta']:.1e}) | ADF_Shannon_rk={d['adf_shannon_poly_rank']:2d} | O_p(ADF)={d['Op_from_ADF_poly']}", flush=True)

    results["elapsed_sec"] = round(time.time() - t0, 2)
    out_path = OUT_DIR / "probe_op_fast_sweep_results.json"
    out_path.write_text(json.dumps(results, indent=2), encoding="utf-8")
    print(f"\nSaved verified receipt to {out_path} in {results['elapsed_sec']}s.", flush=True)


if __name__ == "__main__":
    main()
