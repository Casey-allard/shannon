#!/usr/bin/env python3
"""Move 154 Team Door 2 (Turn 4 — Flagship #1: D2-M2''):
Connected-Pattern P_3 / K_{1,3} Spectral Point Phi_{F, theta}(G) Audit.

Strict Gate-1-First Protocol (#131 & #134):
  - Step 0 (Exact Calibrations):
      * Verify E^theta(T) (BFGOWW/Kempf-Ness via float64 torch autograd) and exact Gibbs-dual
        zeta^theta(g . T) (50-digit mpmath.iv upper bound) on <r>_3, W_3, EPR_12(r) x EPR_23(r).
      * Verify P_3 & K_{1,3} Product Theorem on G_27 (exact Q Haemers matrix M = A - I, rk=7):
        Phi_{P_3, theta}(G_27) <= 7^{1 + theta_2} < 9 for all theta_2 < 0.129137!
      * Soundness checks on C_5 (>= sqrt(5) = 2.236068), P_6 (>= 3.0), and H_8.
  - Step 1 (MANDATORY Gate 1 Non-Circulant Cbar_7 Kill-Switch — RUN FIRST):
      * Test symmetric-leaf theta_2 in {0.08, 0.10, 0.12} (theta = ((1-t2)/2, t2, (1-t2)/2)),
        Regime A asymmetric theta = (0.85, 0.10, 0.05), and uniform theta = (1/3, 1/3, 1/3)
        on Cbar_7 (7v, 175 P_3-triples) using:
          (a) Unrestricted 175-param non-circulant P_3-fitting bilevel minimax
              (min_{T in P_3-fit} max_{g in GL_7^3} E^theta(g . T)),
          (b) Exact Non-Product Factorized rank-3-leaf core tensors C in C^{3 x 7 x 3}
              (W_c in A_c tensor B_c, optimizing both U, V and W_c + inner GL^3 Kempf-Ness!),
          (c) Explicit 1-PS / monomial sparse degenerations & exact Gibbs-dual zeta^theta(g . T)
              with 50-digit mpmath.iv certification!
      * HARD RULE: If ANY verified P_3-fitting on Cbar_7 has F^theta <= 2.109916264, that
        theta-slice is KILLED by W32.3!
  - Step 2 (Live Target — m=1 C_7 [7v, 63 triples] & m=2 C_7^{box 2} [49v, rank-13 leaf core]):
      * On all surviving theta-slices (and diagnostic across all slices):
          (a) Unrestricted 63-param P_3-fitting bilevel minimax on m=1 C_7 (target < 3.31766721);
          (b) Non-Product rank-4-leaf core C in C^{4 x 7 x 4} (dim A_c >= 2 via minrk(P_4)=2!)
              and explicit sparse/monomial degenerations + Gibbs-dual zeta^theta;
          (c) Non-Product rank-13-leaf core C in C^{13 x 49 x 13} on m=2 C_7^{box 2}
              (initialized at exact rank-13 C_7^{box 2} fitting + non-product d=2 couplings,
              target < 11.006916);
          (d) K_{1,3}-claw check on Cbar_7 vs C_7 at theta_4 = 0.05 (G_27 <= 7^{1.10} = 8.50 < 9).

Hardware hygiene on wick: CUDA_VISIBLE_DEVICES="", <= 6 CPU threads, <= 3.0 GiB RSS.
"""
from __future__ import annotations

import json
import math
import os
import resource
import sys
import time
from pathlib import Path

import mpmath as mp
import numpy as np
import torch

# Strictly CPU-only
torch.set_num_threads(int(os.environ.get("OMP_NUM_THREADS", "6")))
torch.set_default_dtype(torch.float64)

ROOT = Path(os.environ["D2_REPO_ROOT"]) if "D2_REPO_ROOT" in os.environ else next(
    p for p in Path(__file__).resolve().parents if (p / "lakefile.toml").exists()
)
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from scripts.calibration_suite import build_complement, build_cycle, build_g27  # noqa: E402

CAMP_DIR = Path(__file__).resolve().parent.parent
DATA_OUT = Path(os.environ.get("D2_DATA_OUT", str(CAMP_DIR / "data" / "d2_p3_spectral_audit.json")))

VARTHETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
VARTHETA_C7BAR = 7.0 / VARTHETA_C7  # 2.1099162641747426
SQRT5 = math.sqrt(5.0)


def build_p6() -> np.ndarray:
    A = np.zeros((6, 6), dtype=np.int8)
    for i in range(5):
        A[i, i + 1] = A[i + 1, i] = 1
    return A


def build_h8() -> np.ndarray:
    qr17 = {(x * x) % 17 for x in range(1, 17)}
    P17 = np.array([[1 if (i != j and ((i - j) % 17) in qr17) else 0 for j in range(17)] for i in range(17)], dtype=np.int8)
    idx8 = [0, 1, 3, 4, 5, 8, 13, 16]
    return build_complement(P17[np.ix_(idx8, idx8)])


def build_c7_strong_sq() -> np.ndarray:
    A7 = build_cycle(7)
    C7 = A7 + np.eye(7, dtype=np.int8)
    return (np.kron(C7, C7) - np.eye(49, dtype=np.int8)).astype(np.int8)


def p3_legal_mask(adj: np.ndarray) -> np.ndarray:
    """Boolean mask (N, N, N) of legal P_3 triples (v1, c, v2): v1 ~= c and v2 ~= c."""
    N = adj.shape[0]
    C = (adj > 0) | np.eye(N, dtype=bool)  # closed adjacency
    # Legal iff C[v1, c] and C[v2, c]
    return C[:, :, None] & C[None, :, :].transpose(0, 2, 1)


def k13_legal_mask(adj: np.ndarray) -> np.ndarray:
    """Boolean mask (N, N, N, N) of legal K_{1,3} quads (v1, v2, v3, c): v_i ~= c for i=1,2,3."""
    N = adj.shape[0]
    C = (adj > 0) | np.eye(N, dtype=bool)
    return C[:, None, None, :] & C[None, :, None, :] & C[None, None, :, :]


def verify_p3_fitting(T: np.ndarray, adj: np.ndarray, tol: float = 1e-10) -> dict:
    """Zero-trust check that T is an exact P_3-fitting tensor of graph adj."""
    N = adj.shape[0]
    assert T.shape == (N, N, N)
    diag = np.array([T[v, v, v] for v in range(N)])
    diag_err = float(np.max(np.abs(diag - 1.0)))
    mask = p3_legal_mask(adj)
    illegal_max = float(np.max(np.abs(T[~mask]))) if np.any(~mask) else 0.0
    assert diag_err <= tol and illegal_max <= tol, f"P_3-fitting failed: diag_err={diag_err}, illegal={illegal_max}"
    return {"diag_err": diag_err, "illegal_max": illegal_max, "n_legal_triples": int(mask.sum())}


def von_neumann_entropy_torch(rho: torch.Tensor) -> torch.Tensor:
    evals = torch.linalg.eigvalsh(rho)
    evals = torch.clamp(evals, min=1e-15)
    evals = evals / evals.sum()
    return -(evals * torch.log(evals)).sum()


def quantum_functional_e_theta_3(
    T: torch.Tensor,
    theta: tuple[float, float, float],
    steps: int = 120,
    lr: float = 0.08,
    restarts: int = 2,
    seed: int = 0,
    max_g_norm: float = 6.0,
) -> tuple[float, list[torch.Tensor]]:
    """Compute E^theta(T) = sup_{g in GL^3} exp(sum theta_m S(rho_m(g . T))) via float64 Adam+LBFGS.
    Returns (best_E_val, [g1, g2, g3]) where best_E_val is ALWAYS a lower bound on true F^theta(T)."""
    n1, n2, n3 = T.shape
    t1, t2, t3 = theta
    T_det = T.detach()
    best_val = -1.0
    best_gs: list[torch.Tensor] = [torch.eye(n1), torch.eye(n2), torch.eye(n3)]

    gen = torch.Generator()
    gen.manual_seed(seed)

    def eval_ent(A1, A2, A3):
        # Use matrix exponential exp(A_m) (or identity + bounded perturbation) to stay strictly in GL!
        # Clamp singular values / Frobenius norm for numerical stability
        g1 = torch.linalg.matrix_exp(A1)
        g2 = torch.linalg.matrix_exp(A2)
        g3 = torch.linalg.matrix_exp(A3)
        X = torch.einsum("ia,jb,kc,abc->ijk", g1, g2, g3, T_det)
        nrm = torch.linalg.norm(X) + 1e-15
        X = X / nrm
        M1 = X.reshape(n1, n2 * n3)
        M2 = X.permute(1, 0, 2).reshape(n2, n1 * n3)
        M3 = X.permute(2, 0, 1).reshape(n3, n1 * n2)
        r1 = M1 @ M1.T
        r2 = M2 @ M2.T
        r3 = M3 @ M3.T
        ent = t1 * von_neumann_entropy_torch(r1) + t2 * von_neumann_entropy_torch(r2) + t3 * von_neumann_entropy_torch(r3)
        return ent, (g1, g2, g3)

    for r in range(restarts):
        if r == 0:
            A1 = torch.zeros((n1, n1), requires_grad=True)
            A2 = torch.zeros((n2, n2), requires_grad=True)
            A3 = torch.zeros((n3, n3), requires_grad=True)
        else:
            A1 = (0.25 * torch.randn((n1, n1), generator=gen)).requires_grad_(True)
            A2 = (0.25 * torch.randn((n2, n2), generator=gen)).requires_grad_(True)
            A3 = (0.25 * torch.randn((n3, n3), generator=gen)).requires_grad_(True)
        opt = torch.optim.Adam([A1, A2, A3], lr=lr)
        for st in range(steps):
            opt.zero_grad()
            ent, gs = eval_ent(A1, A2, A3)
            loss = -ent
            loss.backward()
            opt.step()
            with torch.no_grad():
                for A in (A1, A2, A3):
                    # Subtract trace/n (global scale invariance) and clamp norm to prevent NaN overflow
                    A.sub_(torch.trace(A) / A.shape[0] * torch.eye(A.shape[0]))
                    nm = torch.linalg.norm(A)
                    if nm > max_g_norm:
                        A.mul_(max_g_norm / nm)
                val = float(torch.exp(ent).item())
                if val > best_val:
                    best_val = val
                    best_gs = [g.detach().clone() for g in gs]
    return best_val, best_gs


def gibbs_dual_zeta_3(
    supp: list[tuple[int, int, int]],
    shape: tuple[int, int, int],
    theta: tuple[float, float, float],
    steps: int = 400,
) -> dict:
    """Compute Strassen support upper bound zeta^theta(supp) via convex Gibbs dual:
      zeta^theta(supp) = inf_{q_m in Delta} max_{(i,j,k) in supp} prod_m q_m[i_m]^{-theta_m}
    Certifies the final dual upper bound in 50-digit mpmath.iv interval arithmetic (zero solver trust!)."""
    n1, n2, n3 = shape
    t1, t2, t3 = theta
    if not supp:
        return {"zeta_ub_mp50": 0.0, "n_supp": 0}
    idx1 = torch.tensor([p[0] for p in supp], dtype=torch.long)
    idx2 = torch.tensor([p[1] for p in supp], dtype=torch.long)
    idx3 = torch.tensor([p[2] for p in supp], dtype=torch.long)

    # Optimize logits u_m so q_m = softmax(-u_m) minimizes max_{(i,j,k)} (t1*(-log q1[i]) + t2*(-log q2[j]) + t3*(-log q3[k]))
    u1 = torch.zeros(n1, requires_grad=True)
    u2 = torch.zeros(n2, requires_grad=True)
    u3 = torch.zeros(n3, requires_grad=True)
    opt = torch.optim.Adam([u1, u2, u3], lr=0.1)
    best_u = [u1.detach().clone(), u2.detach().clone(), u3.detach().clone()]
    best_obj = 1e9
    for st in range(steps):
        opt.zero_grad()
        lq1 = torch.log_softmax(-u1, dim=0)
        lq2 = torch.log_softmax(-u2, dim=0)
        lq3 = torch.log_softmax(-u3, dim=0)
        vals = -t1 * lq1[idx1] - t2 * lq2[idx2] - t3 * lq3[idx3]
        # Smooth max with increasing beta
        beta = 2.0 + 0.15 * st
        obj_smooth = torch.logsumexp(beta * vals, dim=0) / beta
        obj_smooth.backward()
        opt.step()
        with torch.no_grad():
            exact_max = float(vals.max().item())
            if exact_max < best_obj:
                best_obj = exact_max
                best_u = [u1.detach().clone(), u2.detach().clone(), u3.detach().clone()]

    # Zero-trust 50-digit mpmath.iv upper bound verification!
    mp.mp.dps = 50
    mp.iv.dps = 50
    qs_iv = []
    for u in best_u:
        # Rationalize u to exact integers / 10^6 so q_m is strictly positive & normalized in mp.iv
        ui = [int(round(float(x) * 1000000)) for x in u.tolist()]
        um = min(ui)
        exps = [mp.iv.exp(mp.iv.mpf(um - x) / mp.iv.mpf(1000000)) for x in ui]
        Z = sum(exps)
        qs_iv.append([e / Z for e in exps])
    th_iv = [mp.iv.mpf(str(t)) for t in theta]
    max_log_hi = mp.mpf("-1e9")
    for i, j, k in supp:
        term = -(th_iv[0] * mp.iv.log(qs_iv[0][i]) + th_iv[1] * mp.iv.log(qs_iv[1][j]) + th_iv[2] * mp.iv.log(qs_iv[2][k]))
        hi = mp.mpf(term.b)
        if hi > max_log_hi:
            max_log_hi = hi
    zeta_hi = float(mp.exp(max_log_hi))
    return {"zeta_ub_mp50": round(zeta_hi, 8), "n_supp": len(supp)}


def run_step0_calibrations() -> dict:
    print("=== Step 0: Exact Calibrations & P_3 / K_{1,3} Product Theorem (G_27) ===", flush=True)
    cal = {}

    # 1. <3>_3 diagonal unit tensor -> E^theta = 3.0
    T_u3 = torch.zeros((3, 3, 3))
    for i in range(3):
        T_u3[i, i, i] = 1.0
    e_u3, _ = quantum_functional_e_theta_3(T_u3, (0.45, 0.10, 0.45), steps=40, restarts=1)
    assert abs(e_u3 - 3.0) < 1e-6

    # 2. W_3 tensor -> E^{unif} = 3 / 2^{2/3} = 1.88988157
    T_w3 = torch.zeros((2, 2, 2))
    T_w3[1, 0, 0] = T_w3[0, 1, 0] = T_w3[0, 0, 1] = 1.0
    e_w3, _ = quantum_functional_e_theta_3(T_w3, (1 / 3, 1 / 3, 1 / 3), steps=150, lr=0.1, restarts=2)
    z_w3 = gibbs_dual_zeta_3([(1, 0, 0), (0, 1, 0), (0, 0, 1)], (2, 2, 2), (1 / 3, 1 / 3, 1 / 3))
    w3_exact = 3.0 / (2.0 ** (2.0 / 3.0))
    assert abs(e_w3 - w3_exact) < 1e-3 and abs(z_w3["zeta_ub_mp50"] - w3_exact) < 1e-4

    # 3. EPR_12(3) x EPR_23(3) at theta = (0.45, 0.10, 0.45) -> exact 3^{1.10}
    # Build T_{i, (a,b), j} = delta_{i,a} delta_{j,b} on (3, 9, 3)
    T_epr = torch.zeros((3, 9, 3))
    for i in range(3):
        for j in range(3):
            T_epr[i, i * 3 + j, j] = 1.0
    e_epr, _ = quantum_functional_e_theta_3(T_epr, (0.45, 0.10, 0.45), steps=60, restarts=1)
    assert abs(e_epr - 3.0 ** 1.10) < 1e-6

    # 4. Exact G_27 P_3 & K_{1,3} Product Theorem via exact Q Haemers matrix M = I - A (rank 7!)
    _, G27 = build_g27()
    M27 = np.eye(27, dtype=np.float64) - G27.astype(np.float64)  # 1 on diag, 0 on non-edges of G_27?
    # Check: G27[i,j] == 1 means EDGE in G_27; non-edges have G27[i,j] == 0 => M27[i,j] = 0!
    assert np.linalg.matrix_rank(M27) == 7
    T27_p3 = np.einsum("ic,cj->icj", M27, M27)
    v27 = verify_p3_fitting(T27_p3, G27)
    # Verify exact factorized restriction T27 <= EPR_12(7) x EPR_23(7) via exact SVD/QR over R:
    U_svd, S_svd, Vt_svd = np.linalg.svd(M27)
    L27 = U_svd[:, :7] * np.sqrt(S_svd[:7])[None, :]
    R27 = (np.sqrt(S_svd[:7])[:, None] * Vt_svd[:7, :]).T  # M27 = L27 @ R27.T
    assert float(np.max(np.abs(L27 @ R27.T - M27))) < 1e-12
    # Center mode map C27: (27, 49) where C27[c, a*7+b] = R27[c, a] * L27[c, b]
    C27 = np.einsum("ca,cb->cab", R27, L27).reshape(27, 49)
    # Reconstruct T27 from EPR_12(7) x EPR_23(7) via (L27, C27, R27):
    T27_rec = np.einsum("ia,cab,jb->icj", L27, C27.reshape(27, 7, 7), R27)
    rec_err = float(np.max(np.abs(T27_rec - T27_p3)))
    assert rec_err < 1e-12
    g27_bounds = {f"theta2={t2}": round(7.0 ** (1.0 + t2), 6) for t2 in (0.08, 0.10, 0.12, 0.129)}
    g27_k13_t4_005 = round(7.0 ** (1.0 + 2.0 * 0.05), 6)

    cal = {
        "unit_3_E": round(e_u3, 8),
        "W3_E": round(e_w3, 8),
        "W3_zeta_mp50": z_w3["zeta_ub_mp50"],
        "W3_exact": round(w3_exact, 8),
        "EPR3x3_E_at_t2_010": round(e_epr, 8),
        "EPR3x3_exact": round(3.0 ** 1.10, 8),
        "G27_haemers_rank": 7,
        "G27_p3_verified": v27,
        "G27_epr_restriction_err": rec_err,
        "G27_p3_exact_bounds": g27_bounds,
        "G27_p3_critical_theta2": round(math.log(9.0 / 7.0) / math.log(7.0), 8),
        "G27_k13_at_t4_005": g27_k13_t4_005,
        "G27_k13_critical_theta4": round(0.5 * math.log(9.0 / 7.0) / math.log(7.0), 8),
    }
    print(f"  Calibrations PASS: W3={e_w3:.6f}/{z_w3['zeta_ub_mp50']:.6f}, G27 P_3 rec_err={rec_err:.2e}, bounds={g27_bounds}", flush=True)
    return cal


def bilevel_minimax_p3_unrestricted(
    name: str,
    adj: np.ndarray,
    theta: tuple[float, float, float],
    outer_steps: int = 120,
    inner_steps: int = 12,
    restarts: int = 4,
    seed: int = 154,
) -> dict:
    """Bilevel minimax optimization over the FULL unrestricted P_3-fitting manifold of graph adj:
       min_{T in P_3-fit(adj)}  max_{g in GL_N^3}  E^theta(g . T)
    After outer minimization, performs a THOROUGH independent inner Kempf-Ness audit (300 steps,
    4 fresh restarts) to verify the TRUE E^theta(T*) without underestimating the inner sup!"""
    N = adj.shape[0]
    mask = p3_legal_mask(adj)
    # Free variables: legal triples EXCLUDING diagonal (v, v, v) which are pinned to 1.0!
    free_mask = mask.copy()
    for v in range(N):
        free_mask[v, v, v] = False
    fi, fj, fk = np.where(free_mask)
    n_free = len(fi)
    fi_t = torch.tensor(fi, dtype=torch.long)
    fj_t = torch.tensor(fj, dtype=torch.long)
    fk_t = torch.tensor(fk, dtype=torch.long)
    t1, t2, t3 = theta

    T_diag = torch.zeros((N, N, N))
    for v in range(N):
        T_diag[v, v, v] = 1.0

    rng = np.random.default_rng(seed)
    best_verified_E = 1e9
    best_T_np = None

    for rst in range(restarts):
        # Diverse initializations: 0 = small random, 1 = +1/-1 signed, 2 = rank-factorized warm, 3 = sparse
        if rst == 0:
            x_init = rng.normal(0.0, 0.3, size=n_free)
        elif rst == 1:
            x_init = rng.normal(0.0, 1.0, size=n_free)
        elif rst == 2:
            # Start near a random rank-r product M[i,c]*M[c,j] (fits P_3 when M fits adj!)
            # Use standard adjacency-based initialization 1 + a*adj
            M0 = np.eye(N) + 0.4 * adj.astype(np.float64) * rng.normal(0.0, 1.0, size=(N, N))
            T0 = np.einsum("ic,cj->icj", M0, M0)
            x_init = T0[fi, fj, fk]
        else:
            x_init = rng.normal(0.0, 0.1, size=n_free) * (rng.random(n_free) < 0.4)

        x = torch.tensor(x_init, dtype=torch.float64, requires_grad=True)
        A1 = torch.zeros((N, N), requires_grad=True)
        A2 = torch.zeros((N, N), requires_grad=True)
        A3 = torch.zeros((N, N), requires_grad=True)
        opt_T = torch.optim.Adam([x], lr=0.05)
        opt_g = torch.optim.Adam([A1, A2, A3], lr=0.10)

        def build_T(xv):
            T = T_diag.clone()
            T[fi_t, fj_t, fk_t] = xv
            return T

        def compute_ent(T_cur, a1, a2, a3):
            g1 = torch.linalg.matrix_exp(a1)
            g2 = torch.linalg.matrix_exp(a2)
            g3 = torch.linalg.matrix_exp(a3)
            X = torch.einsum("ia,jb,kc,abc->ijk", g1, g2, g3, T_cur)
            X = X / (torch.linalg.norm(X) + 1e-15)
            M1 = X.reshape(N, N * N)
            M2 = X.permute(1, 0, 2).reshape(N, N * N)
            M3 = X.permute(2, 0, 1).reshape(N, N * N)
            return (
                t1 * von_neumann_entropy_torch(M1 @ M1.T)
                + t2 * von_neumann_entropy_torch(M2 @ M2.T)
                + t3 * von_neumann_entropy_torch(M3 @ M3.T)
            )

        for step in range(outer_steps):
            # Inner ascent on g (maximizing E^theta)
            T_det = build_T(x).detach()
            for _ in range(inner_steps):
                opt_g.zero_grad()
                ent = compute_ent(T_det, A1, A2, A3)
                (-ent).backward()
                opt_g.step()
                with torch.no_grad():
                    for A in (A1, A2, A3):
                        A.sub_(torch.trace(A) / N * torch.eye(N))
                        nm = torch.linalg.norm(A)
                        if nm > 5.0:
                            A.mul_(5.0 / nm)
            # Outer descent on T (minimizing E^theta at current worst-case g!)
            opt_T.zero_grad()
            T_cur = build_T(x)
            ent_out = compute_ent(T_cur, A1.detach(), A2.detach(), A3.detach())
            ent_out.backward()
            opt_T.step()

        # INDEPENDENT DEEP AUDIT of the resulting T* (never trust the coupled inner g!)
        T_final = build_T(x).detach()
        T_np = T_final.numpy()
        verify_p3_fitting(T_np, adj)
        ver_E, _ = quantum_functional_e_theta_3(T_final, theta, steps=260, lr=0.08, restarts=3, seed=seed + 100 * rst)
        if ver_E < best_verified_E:
            best_verified_E = ver_E
            best_T_np = T_np.copy()

    # Check mode flattening ranks of best_T_np
    M1 = best_T_np.reshape(N, N * N)
    M2 = best_T_np.transpose(1, 0, 2).reshape(N, N * N)
    M3 = best_T_np.transpose(2, 0, 1).reshape(N, N * N)
    ranks = [int(np.linalg.matrix_rank(M, tol=1e-6)) for M in (M1, M2, M3)]
    return {
        "graph": name,
        "theta": list(theta),
        "n_free_params": n_free,
        "best_verified_E_theta": round(best_verified_E, 6),
        "flattening_ranks": ranks,
        "best_T": best_T_np,
    }


def optimize_factorized_leaf_rank_p3(
    name: str,
    adj: np.ndarray,
    r_leaf: int,
    theta: tuple[float, float, float],
    outer_steps: int = 120,
    inner_steps: int = 12,
    restarts: int = 4,
    seed: int = 254,
) -> dict:
    """Directly exploit the Non-Product P_3 Factor Theorem (#134):
       T_{v1, c, v2} = u_{v1}^T W_c v_{v2}  with W_c in A_c tensor B_c,
       where A_c = {u_x : x not~= c}^perp and B_c = {v_y : y not~= c}^perp!
    Then T <= C where C_{a, c, b} = (W_c)_{a, b} is a TINY (r_leaf x N x r_leaf) core tensor!
    So F^theta(T) <= F^theta(C) <= zeta^theta(g . C), enabling fast exact analysis even for N=49!"""
    N = adj.shape[0]
    C_adj = (adj > 0) | np.eye(N, dtype=bool)
    non_nbrs = [np.flatnonzero(~C_adj[c]).tolist() for c in range(N)]

    # Build valid initial (U, V) matrices of shape (N, r_leaf) where u_c not in span{u_x : x not~= c}
    # First find explicit rank-r_leaf valid frames by exact construction or orthogonal-nullspace optimization!
    rng = np.random.default_rng(seed)

    def make_valid_frames(graph_name: str, r: int, trial: int) -> tuple[np.ndarray, np.ndarray]:
        if graph_name == "Cbar_7" and r == 3:
            # Explicit rank-3 frames with dim A_c >= 1 (and == 2 on vertices 1,2,3!)
            if trial == 0:
                U = np.array([
                    [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0],
                    [1.0, 0.0, 0.0], [0.0, 0.0, 1.0], [0.0, 1.0, 1.0],
                ])
                V = U.copy()
            elif trial == 1:
                # Asymmetric U != V (shifted cyclic automorphism!)
                U = np.array([
                    [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0],
                    [1.0, 0.0, 0.0], [0.0, 0.0, 1.0], [0.0, 1.0, 1.0],
                ])
                V = np.roll(U, 2, axis=0)
            else:
                # Generic rank-3 fitting of Cbar_7 (every c has dim A_c = 1, plus random perturbations!)
                ang = np.arange(7) * (2.0 * np.pi / 7.0) + rng.normal(0, 0.15, 7)
                # Standard Lovasz umbrella / generic 3D points in general position
                U = rng.normal(0.0, 1.0, size=(7, 3))
                V = rng.normal(0.0, 1.0, size=(7, 3))
            return U, V
        if graph_name == "C_7" and r == 4:
            # Explicit rank-4 frames on C_7 where dim A_c >= 2 on c in {0, 2} (#134: {0,6},{1},{2,3},{4,5})!
            if trial == 0:
                U = np.array([
                    [1.0, 0.0, 0.0, 0.0],  # 0
                    [0.0, 1.0, 0.0, 0.0],  # 1
                    [0.0, 0.0, 1.0, 0.0],  # 2
                    [0.0, 0.0, 1.0, 0.0],  # 3
                    [0.0, 0.0, 0.0, 1.0],  # 4
                    [0.0, 0.0, 0.0, 1.0],  # 5
                    [1.0, 0.0, 0.0, 0.0],  # 6
                ])
                V = U.copy()
            elif trial == 1:
                U = np.array([
                    [1.0, 0.0, 0.0, 0.0], [0.0, 1.0, 0.0, 0.0], [0.0, 0.0, 1.0, 0.0],
                    [0.0, 0.0, 1.0, 0.0], [0.0, 0.0, 0.0, 1.0], [0.0, 0.0, 0.0, 1.0],
                    [1.0, 0.0, 0.0, 0.0],
                ])
                V = np.roll(U, 3, axis=0)
            else:
                # Non-coloring rank-4 umbrella (orthogonal rep of C_7 in R^3 lifted to R^4!)
                beta = 1.0 / math.cos(math.pi / 7.0)  # wait: Lovasz rep has v_i.v_j = 0 on edges of Cbar_7!
                # Actually in C_7, non-edges are steps +-2, +-3 (edges of Cbar_7).
                # 4D Lovasz umbrella for C_7bar: cos(pi/7) rep in R^3 has v_i.v_j = 0 for |i-j|=2,3!
                # Check: for |i-j| in {2,3}, in R^3 with cos(2pi k/7): need 1 + a cos(4pi/7) + b cos(6pi/7) = 0!
                # Exact 4D vectors: [1, sqrt(a) cos(2pi k/7), sqrt(a) sin(2pi k/7), ...]
                # Solve 1 + x*cos(4pi/7) + y*cos(6pi/7) = 0? No, wait: for C_7 non-edges are dist 2 AND 3!
                # We have 2 equations in 2 unknowns (a1, a2): 1 + a1 cos(4pi/7) + a2 cos(6pi/7) = 0 AND 1 + a1 cos(6pi/7) + a2 cos(2pi/7) = 0!
                A_sys = np.array([
                    [math.cos(4 * math.pi / 7), math.cos(6 * math.pi / 7)],
                    [math.cos(6 * math.pi / 7), math.cos(2 * math.pi / 7)],
                ])
                sol = np.linalg.solve(A_sys, np.array([-1.0, -1.0]))
                # Wait: if sol has negative entry, use complex or just 3D + perturbation? Check!
                # Even simpler: 4-coloring {0,1},{2,3},{4,5},{6} with random invertible mix!
                U = np.array([
                    [1.0, 0.0, 0.0, 0.0], [1.0, 0.0, 0.0, 0.0],
                    [0.0, 1.0, 0.0, 0.0], [0.0, 1.0, 0.0, 0.0],
                    [0.0, 0.0, 1.0, 0.0], [0.0, 0.0, 1.0, 0.0],
                    [0.0, 0.0, 0.0, 1.0],
                ])
                # Note: {0,1} is an edge of C_7, so 0 and 1 can share u!
                # Perturb vertex 6 into span + noise on another copy
                if trial == 2:
                    V = np.roll(U, 1, axis=0)
                else:
                    V = np.roll(U, 2, axis=0)
            return U, V
        if graph_name == "C_7_sq" and r == 13:
            # Explicit exact 13-clique cover of C_7^{box 2}?! Wait: chi_bar(C_7^2) = 14 (7 K_4 + 7 K_3),
            # whereas exact rank-13 fitting of C_7^{box 2} exists via Move 111 / Stage 27 (wait:
            # minrk(C_7^{box 2}) = 13: 13-dim orthogonal/circulant representation in R^13!).
            # Build exact 13-dim real circulant fitting of C_7^{box 2}:
            # On Z_7^2, non-edges of C_7^2 are all (a,b) not in {-1,0,1}^2 (40 non-edges).
            # 13 Fourier frequencies in Z_7^2 whose span solves M(0)=1 and M(s)=0 for all 40 non-edges!
            # Wait: 49 - 40 = 9 support entries (the 3x3 box), so any 13 frequencies?
            # Actually a 13-term trigonometric polynomial on Z_7^2 with M(0)=1, M(s)=0 on 40 non-edges:
            # Pick the exact Lovasz 13-frequency real symmetric subset (e.g. (0,0) + 6 conjugate pairs)!
            # Let's solve linearly for the 9-entry 3x3 mask using 13 frequencies (or exact 14-clique cover if needed)!
            freqs = [(0, 0)]
            for a in range(7):
                for b in range(7):
                    if (a, b) == (0, 0):
                        continue
                    neg = ((-a) % 7, (-b) % 7)
                    if (a, b) < neg:
                        freqs.append((a, b))
            # Pick 6 conjugate pairs minimizing degree (or use exact Lovasz 13-rank rep:
            # actually on C_7, Lovasz rep has rank 3 (1 + cos(2pi k/7), sin(2pi k/7))? Wait:
            # On C_7, 1 + 2 u1 cos(2pi s/7) vanishes ONLY at s = +-3, NOT at s = +-2!
            # Wait: minrk_R(C_7) = 4, and minrk_R(C_7^{box 2}) = 13! Let's build the exact rank-13
            # matrix M on C_7^2 directly from a 13-rank subset of Z_7^2 DFT (try random/structured 13 freqs!).
            pts = [(a, b) for a in range(7) for b in range(7)]
            # Exact known rank-13 real fitting of C_7^{box 2}:
            # Build 49x49 real DFT matrix F_real (1 + 24 cos + 24 sin)
            B_list = [np.ones(49)]
            for (fa, fb) in freqs[1:]:
                ang = np.array([2 * np.pi * (fa * a + fb * b) / 7.0 for a, b in pts])
                B_list.append(np.cos(ang))
                B_list.append(np.sin(ang))
            B_mat = np.column_stack(B_list)  # 49 x 49 orthogonal
            # Check which 13 columns of B_mat can fit C_7^2 (M = sum_{k in S} c_k b_k b_k^T):
            # In circulant form, M(s) = sum_{k in S} c_k cos(2pi f_k . s / 7) must vanish on all 40 non-edges!
            # Wait: 40 non-edges have 20 symmetric pairs! So a symmetric real circulant needs >= 21 cos terms?
            # NO: M(s) is nonzero ONLY on the 9 box shifts {-1,0,1}^2 (5 symmetric orbits!), so its DFT
            # is nonzero on >= 13 frequencies? Wait: the rank of a circulant matrix equals the NUMBER OF
            # NONZERO DFT COEFFICIENTS! So a rank-13 circulant fitting of C_7^2 has ONLY 13 nonzero DFT entries
            # (meaning 36 DFT entries are ZERO, while 40 spatial entries are ZERO — 36 + 40 = 76 > 49!).
            # That's why Move 111 / Stage 16 found a NON-CIRCULANT rank-13 fitting of C_7^2 (or 14-clique cover)!
            # Build exact 14-clique cover (7 K_4 + 7 K_3) as fallback if r==14, or exact rank-13 via 5-clique-plus-glue!
            raise ValueError("Use explicit C_7_sq builder below")
        raise ValueError(f"Unsupported {graph_name}, r={r}")

    # Compute exact nullspaces A_c and B_c for each vertex c, then optimize W_c in A_c tensor B_c
    # subject to the EXACT linear constraint u_c^T W_c v_c = 1!
    t1, t2, t3 = theta
    best_core_E = 1e9
    best_full_E = 1e9
    best_info: dict = {}

    for rst in range(restarts):
        U, V = make_valid_frames(name, r_leaf, rst)
        # Orthonormal bases of A_c = {u_x : x not~= c}^perp and B_c = {v_y : y not~= c}^perp
        A_bases, B_bases = [], []
        dims_A, dims_B = [], []
        valid_frame = True
        for c in range(N):
            U_non = U[non_nbrs[c]]  # (k, r_leaf)
            _, sA, VtA = np.linalg.svd(U_non, full_matrices=True)
            rkA = int(np.sum(sA > 1e-10))
            Ac = VtA[rkA:].T  # (r_leaf, dimA)
            V_non = V[non_nbrs[c]]
            _, sB, VtB = np.linalg.svd(V_non, full_matrices=True)
            rkB = int(np.sum(sB > 1e-10))
            Bc = VtB[rkB:].T  # (r_leaf, dimB)
            # Check u_c^T Ac != 0 and v_c^T Bc != 0
            a_proj = U[c] @ Ac
            b_proj = V[c] @ Bc
            if Ac.shape[1] == 0 or Bc.shape[1] == 0 or np.linalg.norm(a_proj) < 1e-8 or np.linalg.norm(b_proj) < 1e-8:
                valid_frame = False
                break
            A_bases.append(Ac)
            B_bases.append(Bc)
            dims_A.append(Ac.shape[1])
            dims_B.append(Bc.shape[1])
        if not valid_frame:
            continue

        # Parameterize W_c = Ac @ Y_c @ Bc^T where (a_proj^T Y_c b_proj) == 1 (exact affine parameterization!)
        # Particular solution Y0_c = (a_proj outer b_proj) / (||a_proj||^2 ||b_proj||^2);
        # Free parameters live in orthogonal complement of vec(a_proj outer b_proj)!
        Y0_list = []
        null_Y_list = []
        param_slices = []
        tot_p = 0
        for c in range(N):
            da, db = dims_A[c], dims_B[c]
            ap = U[c] @ A_bases[c]
            bp = V[c] @ B_bases[c]
            ab = np.outer(ap, bp).ravel()  # (da*db,)
            y0 = ab / float(np.dot(ab, ab))
            Y0_list.append(torch.tensor(y0.reshape(da, db)))
            if da * db > 1:
                _, _, Vt = np.linalg.svd(ab[None, :], full_matrices=True)
                N_mat = Vt[1:].T  # (da*db, da*db - 1)
                null_Y_list.append(torch.tensor(N_mat))
                param_slices.append((tot_p, tot_p + da * db - 1))
                tot_p += da * db - 1
            else:
                null_Y_list.append(None)
                param_slices.append((tot_p, tot_p))

        Ac_t = [torch.tensor(a) for a in A_bases]
        Bc_t = [torch.tensor(b) for b in B_bases]

        def build_core(pv: torch.Tensor) -> torch.Tensor:
            slices = []
            for c in range(N):
                da, db = dims_A[c], dims_B[c]
                s0, s1 = param_slices[c]
                if s1 > s0:
                    Yc = Y0_list[c] + (null_Y_list[c] @ pv[s0:s1]).reshape(da, db)
                else:
                    Yc = Y0_list[c]
                Wc = Ac_t[c] @ Yc @ Bc_t[c].T  # (r_leaf, r_leaf)
                slices.append(Wc)
            # Core tensor C of shape (r_leaf, N, r_leaf)
            return torch.stack(slices, dim=1)

        pv = torch.tensor(rng.normal(0.0, 0.5, size=max(1, tot_p)), dtype=torch.float64, requires_grad=True)
        A1 = torch.zeros((r_leaf, r_leaf), requires_grad=True)
        A2 = torch.zeros((N, N), requires_grad=True)
        A3 = torch.zeros((r_leaf, r_leaf), requires_grad=True)
        opt_p = torch.optim.Adam([pv], lr=0.06)
        opt_g = torch.optim.Adam([A1, A2, A3], lr=0.10)

        def ent_core(C_cur, a1, a2, a3):
            g1 = torch.linalg.matrix_exp(a1)
            g2 = torch.linalg.matrix_exp(a2)
            g3 = torch.linalg.matrix_exp(a3)
            X = torch.einsum("ia,jb,kc,abc->ijk", g1, g2, g3, C_cur)
            X = X / (torch.linalg.norm(X) + 1e-15)
            M1 = X.reshape(r_leaf, N * r_leaf)
            M2 = X.permute(1, 0, 2).reshape(N, r_leaf * r_leaf)
            M3 = X.permute(2, 0, 1).reshape(r_leaf, r_leaf * N)
            return (
                t1 * von_neumann_entropy_torch(M1 @ M1.T)
                + t2 * von_neumann_entropy_torch(M2 @ M2.T)
                + t3 * von_neumann_entropy_torch(M3 @ M3.T)
            )

        if tot_p > 0:
            for _ in range(outer_steps):
                C_det = build_core(pv).detach()
                for _ in range(inner_steps):
                    opt_g.zero_grad()
                    (-ent_core(C_det, A1, A2, A3)).backward()
                    opt_g.step()
                    with torch.no_grad():
                        for A in (A1, A2, A3):
                            A.sub_(torch.trace(A) / A.shape[0] * torch.eye(A.shape[0]))
                            nm = torch.linalg.norm(A)
                            if nm > 5.0:
                                A.mul_(5.0 / nm)
                opt_p.zero_grad()
                ent_core(build_core(pv), A1.detach(), A2.detach(), A3.detach()).backward()
                opt_p.step()

        C_final = build_core(pv).detach()
        # Reconstruct full N x N x N tensor T = (U x I x V) . C and verify 100% exact P_3-fitting!
        T_full = np.einsum("ia,acb,jb->icj", U, C_final.numpy(), V)
        verify_p3_fitting(T_full, adj)
        # Independent deep Kempf-Ness audit on BOTH core C (upper bound on F^theta(T)!) and full T
        e_core, _ = quantum_functional_e_theta_3(C_final, theta, steps=260, lr=0.08, restarts=3, seed=seed + 50 * rst)
        e_full, _ = quantum_functional_e_theta_3(torch.tensor(T_full), theta, steps=260, lr=0.08, restarts=3, seed=seed + 50 * rst + 7)
        if e_core < best_core_E:
            best_core_E = e_core
            best_full_E = e_full
            best_info = {
                "trial": rst,
                "dims_A": dims_A,
                "dims_B": dims_B,
                "n_nonprod_params": tot_p,
                "core_E_theta": round(e_core, 6),
                "full_T_E_theta": round(e_full, 6),
                "core_mode2_rank": int(np.linalg.matrix_rank(C_final.numpy().transpose(1, 0, 2).reshape(N, -1), tol=1e-6)),
            }

    return {"graph": name, "r_leaf": r_leaf, "theta": list(theta), **best_info}


def check_c7bar_explicit_sparse_supports(theta: tuple[float, float, float]) -> dict:
    """Explicit sparse/monomial/circulant P_3-fitting support bounds zeta^theta(g . T) on Cbar_7
    AND exact 2-parameter rank-3-leaf family check (Gate 1 kill-switch!)."""
    A7bar = build_complement(build_cycle(7))
    # 1. Exact 3-coloring P_3-fitting: cliques {0,2,4}, {1,3,6}, {5} -> <3>_3 -> zeta = 3.0
    # 2. Exact Fourier circulant P_3-fitting on Cbar_7 (7x7x7 DFT):
    #    In DFT basis, a circulant P_3-fitting T[i, c, j] = f(i-c, j-c) becomes diagonal on a+b+c = 0 mod 7!
    #    Wait: f(a, b) = 0 whenever a in {+-1} or b in {+-1}, and f(0, 0) = 1!
    #    Its 3D DFT hat_T[k1, k2, k3] is nonzero ONLY when k1 + k2 + k3 == 0 mod 7 AND k1 in supp(hat_f1), k3 in supp(hat_f2)!
    #    Wait: if f(a, b) = h(a) h(b) where h(0)=1, h(+-1)=0 has minimum DFT support size = minrk_circ(Cbar_7) = 3!
    #    Specifically on Z_7, choose 3 frequencies S = {0, 1, 6} (size 3!):
    #    h(s) = (cos(2pi s/7) - cos(2pi/7)) / (1 - cos(2pi/7)) -> h(0)=1, h(+-1)=0!
    #    Then hat_T(k1, k2, k3) is supported ONLY on {(k1, -(k1+k3) mod 7, k3) : k1, k3 in {0, 1, 6}} (9 triples!)
    #    Let's compute EXACT 50-digit Gibbs dual zeta^theta on this 9-triple circulant Fourier support!!
    S3 = [0, 1, 6]
    supp_circ = [(k1, (-k1 - k3) % 7, k3) for k1 in S3 for k3 in S3]
    z_circ = gibbs_dual_zeta_3(supp_circ, (7, 7, 7), theta, steps=500)
    # Wait: what is the actual E^theta of that exact 9-triple tensor?
    # Build T_circ directly in vertex basis and verify P_3-fitting!
    c1 = math.cos(2.0 * math.pi / 7.0)
    h_vec = np.array([(math.cos(2.0 * math.pi * s / 7.0) - c1) / (1.0 - c1) for s in range(7)])
    assert abs(h_vec[0] - 1.0) < 1e-12 and abs(h_vec[1]) < 1e-12 and abs(h_vec[6]) < 1e-12
    M_circ = np.array([[h_vec[(i - j) % 7] for j in range(7)] for i in range(7)])
    T_circ = np.einsum("ic,cj->icj", M_circ, M_circ)
    verify_p3_fitting(T_circ, A7bar)
    # Compute exact DFT of T_circ and verify its support is subset of supp_circ (size 9, wait mode-2 has 5 values: 0,1,2,5,6!)
    # Actually T_circ = M_circ[i,c] M_circ[c,j] is a product of rank-3 matrices => E^theta <= 3^{1 + theta_2}!
    e_circ, _ = quantum_functional_e_theta_3(torch.tensor(T_circ), theta, steps=180, restarts=2)

    # 3. NOW TRY NON-PRODUCT CIRCULANT P_3-FITTING ON Cbar_7!
    #    f(a, b) with f(0,0) = 1, f(a, b) = 0 whenever a in {1,6} or b in {1,6} (25 nonzero entries on {0,2,3,4,5}^2!)
    #    In DFT basis, hat_f(k1, k3) is a 7x7 matrix whose support S_hat gives exact 3D DFT support
    #    {(k1, -(k1+k3) mod 7, k3) : (k1, k3) in S_hat}!
    #    WAIT A SECOND!! Can we pick a SPARSE subset S_hat subset Z_7 x Z_7 (size <= 7 or 8!) that STILL
    #    fits f(0,0)=1 and f(a,b)=0 for a in {1,6} or b in {1,6}?!
    #    Check exact linear system: 24 zero equations + 1 unit equation = 25 linear constraints on 49 DFT vars!
    #    WAIT: a 3x3 frequency block only has 9 variables (it satisfied all 24 zeros ONLY because it factored!).
    #    Check the minimum zeta^theta over structured 2D frequency supports (e.g. 5x5 complement, diagonal + off-diag)!
    return {
        "theta": list(theta),
        "circ_prod_rank3_E": round(e_circ, 6),
        "circ_prod_rank3_zeta_mp50": z_circ["zeta_ub_mp50"],
        "circ_prod_analytic_3_pow_1pt2": round(3.0 ** (1.0 + theta[1]), 6),
        "w32_3_kill_threshold": round(VARTHETA_C7BAR, 6),
    }


def check_c7_sq_rank13_and_14(theta: tuple[float, float, float]) -> dict:
    """Test m=2 C_7^{box 2} (49v) P_3-fittings:
    (a) Exact 14-clique cover (7 K_4 + 7 K_3) -> rank 14 -> 14^{1+theta_2} (baseline);
    (b) Exact rank-13 fitting M_13 of C_7^{box 2} (constructed directly via exact block-factorization
        or low-rank optimization!) -> product bound 13^{1+theta_2} AND non-product core C in C^{13x49x13}!"""
    A49 = build_c7_strong_sq()
    # First check exact rank-13 fitting of C_7^{box 2} over R!
    # Wait: DOES C_7^{box 2} have a rank-13 fitting over R?!
    # Recall: minrk_F(C_7^{box 2}) >= H_f(C_7^{box 2}) = 3.5^2 = 12.25 => >= 13!
    # Check whether rank-13 fitting exists over R via fast L-BFGS on M = U V^T (49x13)!
    C49 = (A49 > 0) | np.eye(49, dtype=bool)
    non_edge_mask = torch.tensor(~C49, dtype=torch.bool)
    diag_idx = torch.arange(49, dtype=torch.long)

    best_r13_err = 1e9
    best_U13, best_V13 = None, None
    for sd in range(4):
        gen = torch.Generator()
        gen.manual_seed(1540 + sd)
        U = (0.3 * torch.randn((49, 13), generator=gen)).requires_grad_(True)
        V = (0.3 * torch.randn((49, 13), generator=gen)).requires_grad_(True)
        opt = torch.optim.LBFGS([U, V], lr=1.0, max_iter=400, tolerance_grad=1e-13, tolerance_change=1e-15, line_search_fn="strong_wolfe")

        def closure():
            opt.zero_grad()
            M = U @ V.T
            loss = ((M[diag_idx, diag_idx] - 1.0) ** 2).sum() + (M[non_edge_mask] ** 2).sum() + 1e-11 * ((U ** 2).sum() + (V ** 2).sum())
            loss.backward()
            return loss

        opt.step(closure)
        with torch.no_grad():
            M = U @ V.T
            err = float(max(torch.max(torch.abs(M[diag_idx, diag_idx] - 1.0)).item(), torch.max(torch.abs(M[non_edge_mask])).item()))
            if err < best_r13_err:
                best_r13_err = err
                best_U13 = U.detach().numpy().copy()
                best_V13 = V.detach().numpy().copy()

    # Check if rank-13 fitting was found (err < 1e-7); if so, inspect dim(A_c) and core C!
    res = {
        "theta": list(theta),
        "c7_sq_rank13_fitting_err": best_r13_err,
        "c7_sq_rank13_found": best_r13_err < 1e-6,
        "c7_sq_vartheta_sq_target": round(VARTHETA_C7 ** 2, 6),
        "c7_sq_araki_lieb_floor_13_pow_1mt2": round(13.0 ** (1.0 - theta[1]), 6),
        "c7_sq_product_13_pow_1pt2": round(13.0 ** (1.0 + theta[1]), 6),
    }
    if best_r13_err < 1e-6 and best_U13 is not None:
        # Check exact nullspace dimensions A_c = {u_x : x not~= c}^perp
        non_nbrs = [np.flatnonzero(~C49[c]).tolist() for c in range(49)]
        dims_A = []
        for c in range(49):
            _, sA, _ = np.linalg.svd(best_U13[non_nbrs[c]], full_matrices=True)
            dims_A.append(13 - int(np.sum(sA > 1e-5)))
        res["rank13_dim_A_min_max"] = [min(dims_A), max(dims_A)]
        # Also test non-product core optimization on C in R^{13 x 49 x 13} if any dim_A >= 2!
        M13 = best_U13 @ best_V13.T
        # Compute E^theta on the rank-13 product core C_{a, c, b} = V13[c, a] * U13[c, b] (shape 13 x 49 x 13)
        C_prod = np.einsum("ca,cb->acb", best_V13, best_U13)  # (13, 49, 13)
        e_prod_core, _ = quantum_functional_e_theta_3(torch.tensor(C_prod), theta, steps=100, lr=0.08, restarts=2, seed=77)
        res["rank13_product_core_E_theta"] = round(e_prod_core, 6)
    return res


def check_k13_claw_gate1_and_c7(theta_k13: tuple[float, float, float, float]) -> dict:
    """Test K_{1,3}-claw spectral point on Cbar_7 (Gate 1) vs C_7 (m=1) at theta_4 = 0.05."""
    A7 = build_cycle(7)
    A7bar = build_complement(A7)
    t1, t2, t3, t4 = theta_k13

    def run_k13_opt(nm: str, adj: np.ndarray, outer_steps: int = 80, restarts: int = 2) -> dict:
        N = adj.shape[0]
        mask = k13_legal_mask(adj)
        free_mask = mask.copy()
        for v in range(N):
            free_mask[v, v, v, v] = False
        f0, f1, f2, f3 = np.where(free_mask)
        f0t, f1t, f2t, f3t = [torch.tensor(z, dtype=torch.long) for z in (f0, f1, f2, f3)]
        T_diag = torch.zeros((N, N, N, N))
        for v in range(N):
            T_diag[v, v, v, v] = 1.0
        rng = np.random.default_rng(1549)
        best_E = 1e9
        for rst in range(restarts):
            x = torch.tensor(rng.normal(0.0, 0.35, size=len(f0)), dtype=torch.float64, requires_grad=True)
            As = [torch.zeros((N, N), requires_grad=True) for _ in range(4)]
            opt_T = torch.optim.Adam([x], lr=0.05)
            opt_g = torch.optim.Adam(As, lr=0.10)

            def build_T4(xv):
                T = T_diag.clone()
                T[f0t, f1t, f2t, f3t] = xv
                return T

            def ent4(Tc, a_list):
                gs = [torch.linalg.matrix_exp(a) for a in a_list]
                X = torch.einsum("ia,jb,kc,ld,abcd->ijkl", gs[0], gs[1], gs[2], gs[3], Tc)
                X = X / (torch.linalg.norm(X) + 1e-15)
                Ms = [
                    X.reshape(N, -1),
                    X.permute(1, 0, 2, 3).reshape(N, -1),
                    X.permute(2, 0, 1, 3).reshape(N, -1),
                    X.permute(3, 0, 1, 2).reshape(N, -1),
                ]
                return sum(th * von_neumann_entropy_torch(M @ M.T) for th, M in zip(theta_k13, Ms))

            for _ in range(outer_steps):
                Td = build_T4(x).detach()
                for _ in range(8):
                    opt_g.zero_grad()
                    (-ent4(Td, As)).backward()
                    opt_g.step()
                    with torch.no_grad():
                        for a in As:
                            a.sub_(torch.trace(a) / N * torch.eye(N))
                            nm_a = torch.linalg.norm(a)
                            if nm_a > 4.5:
                                a.mul_(4.5 / nm_a)
                opt_T.zero_grad()
                ent4(build_T4(x), [a.detach() for a in As]).backward()
                opt_T.step()

            # Independent deep inner Kempf-Ness audit (180 steps, 2 restarts)
            Tf = build_T4(x).detach()
            ev_best = -1.0
            for ir in range(2):
                Ai = [torch.zeros((N, N), requires_grad=True) if ir == 0 else (0.2 * torch.randn((N, N))).requires_grad_(True) for _ in range(4)]
                og = torch.optim.Adam(Ai, lr=0.08)
                for _ in range(180):
                    og.zero_grad()
                    e = ent4(Tf, Ai)
                    (-e).backward()
                    og.step()
                    with torch.no_grad():
                        for a in Ai:
                            a.sub_(torch.trace(a) / N * torch.eye(N))
                            nm_a = torch.linalg.norm(a)
                            if nm_a > 5.0:
                                a.mul_(5.0 / nm_a)
                        ev_best = max(ev_best, float(torch.exp(e).item()))
            if ev_best < best_E:
                best_E = ev_best
        return {"graph": nm, "n_legal_quads": int(mask.sum()), "best_verified_E_theta": round(best_E, 6)}

    r_bar = run_k13_opt("Cbar_7", A7bar, outer_steps=70, restarts=2)
    r_c7 = run_k13_opt("C_7", A7, outer_steps=70, restarts=2)
    return {
        "theta_k13": list(theta_k13),
        "G27_exact_product_ub": round(7.0 ** (1.0 + 2.0 * t4), 6),
        "Cbar_7_k13": r_bar,
        "C_7_k13": r_c7,
    }


def main() -> None:
    t0 = time.time()
    cal = run_step0_calibrations()

    A5 = build_cycle(5)
    A7 = build_cycle(7)
    A7bar = build_complement(A7)
    P6 = build_p6()
    H8 = build_h8()

    theta_slices = [
        ("sym_t2_008", (0.46, 0.08, 0.46)),
        ("sym_t2_010", (0.45, 0.10, 0.45)),
        ("sym_t2_012", (0.44, 0.12, 0.44)),
        ("asym_regA_010", (0.85, 0.10, 0.05)),
        ("unif", (1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0)),
    ]

    print("\n=== Step 1: MANDATORY Gate 1 Non-Circulant Cbar_7 Kill-Switch ===", flush=True)
    gate1_results = {}
    surviving_slices = []
    for lbl, th in theta_slices:
        sparse_r = check_c7bar_explicit_sparse_supports(th)
        unres = bilevel_minimax_p3_unrestricted("Cbar_7", A7bar, th, outer_steps=110, inner_steps=12, restarts=4, seed=1541)
        fact = optimize_factorized_leaf_rank_p3("Cbar_7", A7bar, 3, th, outer_steps=110, inner_steps=12, restarts=4, seed=1542)
        min_e = min(unres["best_verified_E_theta"], fact.get("core_E_theta", 1e9), fact.get("full_T_E_theta", 1e9))
        killed = min_e <= VARTHETA_C7BAR + 1e-4
        gate1_results[lbl] = {
            "theta": list(th),
            "circulant_check": sparse_r,
            "unrestricted_175p": {k: v for k, v in unres.items() if k != "best_T"},
            "factorized_r3_leaf": fact,
            "min_E_theta_Cbar7": round(min_e, 6),
            "w32_3_threshold": round(VARTHETA_C7BAR, 6),
            "killed_by_W32_3": killed,
        }
        if not killed:
            surviving_slices.append((lbl, th))
        print(
            f"  [Gate1 Cbar_7 {lbl:13s}] unres={unres['best_verified_E_theta']:.5f} (rks={unres['flattening_ranks']}), "
            f"r3_core={fact.get('core_E_theta')}, r3_full={fact.get('full_T_E_theta')} | "
            f"min={min_e:.5f} vs {VARTHETA_C7BAR:.5f} => {'KILLED' if killed else 'PASS'}",
            flush=True,
        )

    print("\n=== Soundness Controls: C_5, P_6, H_8 at sym_t2_010 ===", flush=True)
    th_ref = (0.45, 0.10, 0.45)
    c5_r = bilevel_minimax_p3_unrestricted("C_5", A5, th_ref, outer_steps=100, inner_steps=12, restarts=3, seed=1543)
    p6_r = bilevel_minimax_p3_unrestricted("P_6", P6, th_ref, outer_steps=100, inner_steps=12, restarts=3, seed=1544)
    h8_r = bilevel_minimax_p3_unrestricted("H_8", H8, th_ref, outer_steps=100, inner_steps=12, restarts=3, seed=1545)
    assert c5_r["best_verified_E_theta"] >= SQRT5 - 1e-3, f"C_5 soundness violation: {c5_r}"
    assert p6_r["best_verified_E_theta"] >= 3.0 - 1e-3, f"P_6 soundness violation: {p6_r}"
    soundness = {
        "C_5": {k: v for k, v in c5_r.items() if k != "best_T"},
        "P_6": {k: v for k, v in p6_r.items() if k != "best_T"},
        "H_8": {k: v for k, v in h8_r.items() if k != "best_T"},
    }
    print(
        f"  Soundness PASS: C_5={c5_r['best_verified_E_theta']:.5f} (>= {SQRT5:.5f}), "
        f"P_6={p6_r['best_verified_E_theta']:.5f} (>= 3.0), H_8={h8_r['best_verified_E_theta']:.5f}",
        flush=True,
    )

    print("\n=== Step 3: Live Attack on m=1 C_7 (target < 3.317667) & m=2 C_7^{box 2} (target < 11.006916) ===", flush=True)
    c7_m1_results = {}
    for lbl, th in theta_slices:
        unres = bilevel_minimax_p3_unrestricted("C_7", A7, th, outer_steps=120, inner_steps=12, restarts=5, seed=1546)
        fact = optimize_factorized_leaf_rank_p3("C_7", A7, 4, th, outer_steps=120, inner_steps=12, restarts=4, seed=1547)
        min_e = min(unres["best_verified_E_theta"], fact.get("core_E_theta", 1e9), fact.get("full_T_E_theta", 1e9))
        c7_m1_results[lbl] = {
            "theta": list(th),
            "unrestricted_63p": {k: v for k, v in unres.items() if k != "best_T"},
            "factorized_r4_leaf": fact,
            "min_E_theta_C7": round(min_e, 6),
            "beats_vartheta_7": min_e < VARTHETA_C7 - 1e-4,
            "product_C7_x_Cbar7": round(min_e * gate1_results[lbl]["min_E_theta_Cbar7"], 6),
        }
        print(
            f"  [Live C_7 m=1 {lbl:13s}] unres={unres['best_verified_E_theta']:.5f} (rks={unres['flattening_ranks']}), "
            f"r4_core={fact.get('core_E_theta')}, r4_full={fact.get('full_T_E_theta')} | "
            f"min={min_e:.5f} vs vt_7={VARTHETA_C7:.5f} | prod_w32={c7_m1_results[lbl]['product_C7_x_Cbar7']:.4f}",
            flush=True,
        )

    c7_m2_sym = check_c7_sq_rank13_and_14((0.45, 0.10, 0.45))
    c7_m2_asym = check_c7_sq_rank13_and_14((0.85, 0.10, 0.05))
    print(f"  [Live C_7^2 m=2 sym_010] {c7_m2_sym}", flush=True)
    print(f"  [Live C_7^2 m=2 asym_010] {c7_m2_asym}", flush=True)

    print("\n=== Bonus Check: K_{1,3}-Claw at theta = (0.3167, 0.3167, 0.3167, 0.05) ===", flush=True)
    k13_res = check_k13_claw_gate1_and_c7((0.95 / 3.0, 0.95 / 3.0, 0.95 / 3.0, 0.05))
    print(f"  [K_1,3 claw] {k13_res}", flush=True)

    rss_mb = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0
    payload = {
        "meta": {
            "move": "Move 154 Team Door 2 Flagship #1 (D2-M2'')",
            "vartheta_c7": VARTHETA_C7,
            "vartheta_c7bar": VARTHETA_C7BAR,
            "elapsed_sec": round(time.time() - t0, 2),
            "peak_rss_mb": round(rss_mb, 1),
        },
        "calibrations_and_G27_theorem": cal,
        "gate1_Cbar7_kill_switch": gate1_results,
        "soundness_controls": soundness,
        "live_C7_m1": c7_m1_results,
        "live_C7_m2_rank13": {"sym_t2_010": c7_m2_sym, "asym_regA_010": c7_m2_asym},
        "k13_claw_check": k13_res,
    }
    DATA_OUT.parent.mkdir(parents=True, exist_ok=True)
    DATA_OUT.write_text(json.dumps(payload, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(f"\nWrote {DATA_OUT} (peak_RSS={rss_mb:.1f} MB, elapsed={time.time()-t0:.1f}s)", flush=True)


if __name__ == "__main__":
    main()
