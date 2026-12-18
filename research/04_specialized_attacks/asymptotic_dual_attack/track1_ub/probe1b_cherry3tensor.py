#!/usr/bin/env python3
"""
Probe 1B: Non-Equivariant Cherry-3-Tensor & Full-Support CVZ 3-Tensor Audit
on C_5, C_7^c, and C_7 (over R and C, zero equivariance assumptions).

Tests:
  1. GIT Semistability check on generic T in T_3^{cherry}(G) and T_3^{full}(G).
  2. Exact minimum mode-rank (r, r, r) feasibility for T = (U x V x W) C.
  3. Exact minimum slice-rank (k1, k2, k3) feasibility for T in T_3^{cherry/full}(G).
  4. Direct Nullcone / Unstable-Support F^theta(C) search:
     - Tests Strassen support functionals rho^theta(S) < 2.5 (C_5) and < 3.3177 (C_7)
     - Runs penalized alternating minimax on C in R^{r x r x r} / C^{r x r x r}
       to test if ANY feasible low-rank core C can achieve F^theta(C) < alpha*(G) or < vartheta(G).

Outputs: track1_ub/probe1b_out.json
"""

import json
import math
import time
from typing import Dict, List, Tuple

import numpy as np
from scipy.optimize import minimize

from w323_gate_harness import SQRT5, VART_C7, VART_C7C, adj_complement, adj_cycle

OUT_PATH = "/home/callard/shannon/research/04_specialized_attacks/asymptotic_dual_attack/track1_ub/probe1b_out.json"


def build_support_masks(A: np.ndarray) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Return boolean masks (n, n, n) for valid CVZ 3-tensors of graph G:
      - diag_mask: (i, i, i) — fixed to 1.
      - cherry_mask: non-diagonal triples whose induced subgraph has >= 1 edge
                     AND is connected (edges + cherries + triangles).
      - full_mask: ALL non-diagonal triples {i, j, k} containing >= 1 edge of G.
    """
    n = A.shape[0]
    diag_mask = np.zeros((n, n, n), dtype=bool)
    cherry_mask = np.zeros((n, n, n), dtype=bool)
    full_mask = np.zeros((n, n, n), dtype=bool)

    for i in range(n):
        for j in range(n):
            for k in range(n):
                if i == j == k:
                    diag_mask[i, j, k] = True
                    continue
                e_ij = bool(A[i, j])
                e_jk = bool(A[j, k])
                e_ik = bool(A[i, k])
                if e_ij or e_jk or e_ik:
                    full_mask[i, j, k] = True
                    verts = {i, j, k}
                    if len(verts) == 2 or (int(e_ij) + int(e_jk) + int(e_ik)) >= 2:
                        cherry_mask[i, j, k] = True
    return diag_mask, cherry_mask, full_mask


def apply_modes(T: np.ndarray, A1: np.ndarray, A2: np.ndarray, A3: np.ndarray) -> np.ndarray:
    U = np.tensordot(A1, T, axes=([1], [0]))
    U = np.tensordot(A2, U, axes=([1], [1]))
    U = np.moveaxis(U, 0, 1)
    U = np.tensordot(A3, U, axes=([1], [2]))
    U = np.moveaxis(U, 0, 2)
    return U


def entropy_and_grad_U(U: np.ndarray, theta: Tuple[float, float, float]) -> Tuple[float, np.ndarray]:
    r1, r2, r3 = U.shape
    dims = (r1, r2, r3)
    Z = float(np.real(np.vdot(U, U)))
    if Z < 1e-30:
        return 0.0, np.zeros_like(U)
    sqrtZ = math.sqrt(Z)
    Tp = U / sqrtZ
    is_complex = np.iscomplexobj(U)

    total_S = 0.0
    grad_Tp = np.zeros_like(Tp)
    for mode in range(3):
        th = theta[mode]
        if th == 0.0:
            continue
        dm = dims[mode]
        M = np.moveaxis(Tp, mode, 0).reshape(dm, -1)
        rho = M @ M.conj().T
        rho = 0.5 * (rho + rho.conj().T)
        evals, evecs = np.linalg.eigh(rho)
        evals_c = np.clip(evals, 1e-15, 1.0)
        log_e = np.log(evals_c)
        S_k = float(-np.sum(evals_c * log_e))
        total_S += th * S_k
        coeffs = np.where(evals > 1e-14, -log_e - S_k, 0.0)
        Op = (evecs * coeffs[None, :]) @ evecs.conj().T
        G_flat = Op @ M
        shape_m = [dims[mode]] + [dims[j] for j in range(3) if j != mode]
        G_tensor = np.moveaxis(G_flat.reshape(shape_m), 0, mode)
        grad_Tp += th * G_tensor

    grad_U = (2.0 / sqrtZ) * grad_Tp
    if not is_complex:
        grad_U = np.real(grad_U)
    return total_S, grad_U


def compute_F_theta(
    C: np.ndarray,
    theta: Tuple[float, float, float] = (1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0),
    n_restarts: int = 10,
    complex_gl: bool = True,
    seed: int = 42,
    maxiter: int = 120,
) -> float:
    """Compute F^theta(C) = sup_{A1,A2,A3 in GL} exp(sum theta_k S(rho_k((A1xA2xA3)C)))."""
    rng = np.random.default_rng(seed)
    r1, r2, r3 = C.shape
    Cc = C.astype(np.complex128) if complex_gl else C.astype(np.float64)
    s1, s2, s3 = r1 * r1, r2 * r2, r3 * r3

    def unpack(x):
        if complex_gl:
            o = 0
            A1 = x[o : o + s1].reshape(r1, r1) + 1j * x[o + s1 : o + 2 * s1].reshape(r1, r1)
            o += 2 * s1
            A2 = x[o : o + s2].reshape(r2, r2) + 1j * x[o + s2 : o + 2 * s2].reshape(r2, r2)
            o += 2 * s2
            A3 = x[o : o + s3].reshape(r3, r3) + 1j * x[o + s3 : o + 2 * s3].reshape(r3, r3)
            return A1, A2, A3
        return (
            x[0:s1].reshape(r1, r1),
            x[s1 : s1 + s2].reshape(r2, r2),
            x[s1 + s2 : s1 + s2 + s3].reshape(r3, r3),
        )

    def pack(A1, A2, A3):
        if complex_gl:
            return np.concatenate(
                [A1.real.ravel(), A1.imag.ravel(), A2.real.ravel(), A2.imag.ravel(), A3.real.ravel(), A3.imag.ravel()]
            )
        return np.concatenate([A1.ravel(), A2.ravel(), A3.ravel()])

    def neg_obj_grad(x):
        A1, A2, A3 = unpack(x)
        T23 = np.tensordot(A2, Cc, axes=([1], [1]))
        T23 = np.moveaxis(T23, 0, 1)
        T23 = np.tensordot(A3, T23, axes=([1], [2]))
        T23 = np.moveaxis(T23, 0, 2)
        U = np.tensordot(A1, T23, axes=([1], [0]))

        S, gU = entropy_and_grad_U(U, theta)
        gA1 = gU.reshape(r1, -1) @ T23.reshape(r1, -1).conj().T

        T13 = np.tensordot(A1, Cc, axes=([1], [0]))
        T13 = np.tensordot(A3, T13, axes=([1], [2]))
        T13 = np.moveaxis(T13, 0, 2)
        gA2 = np.moveaxis(gU, 1, 0).reshape(r2, -1) @ np.moveaxis(T13, 1, 0).reshape(r2, -1).conj().T

        T12 = np.tensordot(A1, Cc, axes=([1], [0]))
        T12 = np.tensordot(A2, T12, axes=([1], [1]))
        T12 = np.moveaxis(T12, 0, 1)
        gA3 = np.moveaxis(gU, 2, 0).reshape(r3, -1) @ np.moveaxis(T12, 2, 0).reshape(r3, -1).conj().T

        if complex_gl:
            g = np.concatenate(
                [gA1.real.ravel(), gA1.imag.ravel(), gA2.real.ravel(), gA2.imag.ravel(), gA3.real.ravel(), gA3.imag.ravel()]
            )
        else:
            g = np.concatenate([gA1.real.ravel(), gA2.real.ravel(), gA3.real.ravel()])
        return -S, -g

    best_S = -1e9
    for idx in range(n_restarts):
        if idx == 0:
            A1, A2, A3 = np.eye(r1), np.eye(r2), np.eye(r3)
            if complex_gl:
                A1, A2, A3 = A1.astype(np.complex128), A2.astype(np.complex128), A3.astype(np.complex128)
        else:
            sc = 0.5 if idx < 5 else 1.2
            if complex_gl:
                A1 = np.eye(r1) + sc * (rng.normal(size=(r1, r1)) + 1j * rng.normal(size=(r1, r1)))
                A2 = np.eye(r2) + sc * (rng.normal(size=(r2, r2)) + 1j * rng.normal(size=(r2, r2)))
                A3 = np.eye(r3) + sc * (rng.normal(size=(r3, r3)) + 1j * rng.normal(size=(r3, r3)))
            else:
                A1 = np.eye(r1) + sc * rng.normal(size=(r1, r1))
                A2 = np.eye(r2) + sc * rng.normal(size=(r2, r2))
                A3 = np.eye(r3) + sc * rng.normal(size=(r3, r3))
        res = minimize(neg_obj_grad, pack(A1, A2, A3), method="L-BFGS-B", jac=True, options={"maxiter": maxiter})
        best_S = max(best_S, -float(res.fun))
    return math.exp(best_S)


def check_tucker_feasibility(
    n: int,
    diag_mask: np.ndarray,
    free_mask: np.ndarray,
    r: int,
    core_support: np.ndarray = None,
    complex_mode: bool = False,
    n_restarts: int = 8,
    seed: int = 7,
) -> Dict:
    """
    Test if there exists T = (U x V x W) C (with U,V,W in F^{n x r}, C in F^{r x r x r},
    optionally restricted to core_support) satisfying:
      T[diag_mask] == 1,  T[forbidden_mask] == 0,
    where forbidden_mask = ~(diag_mask | free_mask).
    Uses exact analytical gradients + L-BFGS-B.
    """
    rng = np.random.default_rng(seed)
    constrained_mask = ~free_mask
    target = np.zeros((n, n, n), dtype=np.float64)
    target[diag_mask] = 1.0
    if core_support is None:
        core_support = np.ones((r, r, r), dtype=bool)
    c_idx = np.where(core_support)
    nc = len(c_idx[0])
    nu = n * r

    def unpack(x):
        if complex_mode:
            o = 0
            U = x[o : o + nu].reshape(n, r) + 1j * x[o + nu : o + 2 * nu].reshape(n, r)
            o += 2 * nu
            V = x[o : o + nu].reshape(n, r) + 1j * x[o + nu : o + 2 * nu].reshape(n, r)
            o += 2 * nu
            W = x[o : o + nu].reshape(n, r) + 1j * x[o + nu : o + 2 * nu].reshape(n, r)
            o += 2 * nu
            C = np.zeros((r, r, r), dtype=np.complex128)
            C[c_idx] = x[o : o + nc] + 1j * x[o + nc : o + 2 * nc]
            return U, V, W, C
        else:
            U = x[0:nu].reshape(n, r)
            V = x[nu : 2 * nu].reshape(n, r)
            W = x[2 * nu : 3 * nu].reshape(n, r)
            C = np.zeros((r, r, r), dtype=np.float64)
            C[c_idx] = x[3 * nu : 3 * nu + nc]
            return U, V, W, C

    def loss_and_grad(x):
        U, V, W, C = unpack(x)
        # T = (U x V x W) C
        C23 = np.tensordot(V, C, axes=([1], [1]))
        C23 = np.moveaxis(C23, 0, 1)  # (r, n, r)
        C23 = np.tensordot(W, C23, axes=([1], [2]))
        C23 = np.moveaxis(C23, 0, 2)  # (r, n, n)
        T = np.tensordot(U, C23, axes=([1], [0]))  # (n, n, n)

        R = np.zeros_like(T)
        R[constrained_mask] = T[constrained_mask] - target[constrained_mask]
        loss = float(np.real(np.vdot(R, R)))

        # dL/dT^* = 2 R
        dT = 2.0 * R
        gU = dT.reshape(n, n * n) @ C23.reshape(r, n * n).conj().T

        C13 = np.tensordot(U, C, axes=([1], [0]))  # (n, r, r)
        C13 = np.tensordot(W, C13, axes=([1], [2]))
        C13 = np.moveaxis(C13, 0, 2)  # (n, r, n)
        gV = np.moveaxis(dT, 1, 0).reshape(n, n * n) @ np.moveaxis(C13, 1, 0).reshape(r, n * n).conj().T

        C12 = np.tensordot(U, C, axes=([1], [0]))
        C12 = np.tensordot(V, C12, axes=([1], [1]))
        C12 = np.moveaxis(C12, 0, 1)  # (n, n, r)
        gW = np.moveaxis(dT, 2, 0).reshape(n, n * n) @ np.moveaxis(C12, 2, 0).reshape(r, n * n).conj().T

        gC = apply_modes(dT, U.conj().T, V.conj().T, W.conj().T)
        gC_vec = gC[c_idx]

        if complex_mode:
            g = np.concatenate(
                [
                    gU.real.ravel(),
                    gU.imag.ravel(),
                    gV.real.ravel(),
                    gV.imag.ravel(),
                    gW.real.ravel(),
                    gW.imag.ravel(),
                    gC_vec.real.ravel(),
                    gC_vec.imag.ravel(),
                ]
            )
        else:
            g = np.concatenate([gU.real.ravel(), gV.real.ravel(), gW.real.ravel(), gC_vec.real.ravel()])
        return loss, g

    n_vars = (6 * nu + 2 * nc) if complex_mode else (3 * nu + nc)
    best_loss = 1e9
    best_C = None

    for _ in range(n_restarts):
        x0 = rng.normal(0, 0.7, size=n_vars)
        res = minimize(
            loss_and_grad,
            x0,
            method="L-BFGS-B",
            jac=True,
            options={"maxiter": 600, "ftol": 1e-16, "gtol": 1e-12},
        )
        if res.fun < best_loss:
            best_loss = float(res.fun)
            _, _, _, best_C = unpack(res.x)
            if best_loss < 1e-18:
                break

    out = {"r": r, "complex": complex_mode, "min_feas_loss": best_loss, "feasible": bool(best_loss < 1e-10)}
    if best_loss < 1e-10 and best_C is not None:
        out["F_theta_of_found_core"] = compute_F_theta(best_C, n_restarts=8, complex_gl=True, seed=seed + 99)
    return out


def check_slice_rank_feasibility(
    n: int,
    diag_mask: np.ndarray,
    free_mask: np.ndarray,
    k1: int,
    k2: int,
    k3: int,
    complex_mode: bool = False,
    n_restarts: int = 8,
    seed: int = 19,
) -> Dict:
    """
    Test if there exists T in T_3(G) with slice-rank decomposition (k1, k2, k3):
      T_{ijk} = sum_{a=1}^{k1} u_{ia} M^{(a)}_{jk}
              + sum_{b=1}^{k2} v_{jb} N^{(b)}_{ik}
              + sum_{c=1}^{k3} w_{kc} P^{(c)}_{ij}.
    """
    rng = np.random.default_rng(seed)
    constrained_mask = ~free_mask
    target = np.zeros((n, n, n), dtype=np.float64)
    target[diag_mask] = 1.0

    # Parameter sizes
    s_u, s_M = n * k1, k1 * n * n
    s_v, s_N = n * k2, k2 * n * n
    s_w, s_P = n * k3, k3 * n * n
    total_real = s_u + s_M + s_v + s_N + s_w + s_P
    n_vars = 2 * total_real if complex_mode else total_real

    def unpack(x):
        if complex_mode:
            z = x[:total_real] + 1j * x[total_real:]
        else:
            z = x
        o = 0
        U = z[o : o + s_u].reshape(n, k1); o += s_u
        M = z[o : o + s_M].reshape(k1, n, n); o += s_M
        V = z[o : o + s_v].reshape(n, k2); o += s_v
        N = z[o : o + s_N].reshape(k2, n, n); o += s_N
        W = z[o : o + s_w].reshape(n, k3); o += s_w
        P = z[o : o + s_P].reshape(k3, n, n); o += s_P
        return U, M, V, N, W, P

    def loss_and_grad(x):
        U, M, V, N, W, P = unpack(x)
        T = np.zeros((n, n, n), dtype=U.dtype)
        if k1 > 0:
            T = T + np.tensordot(U, M, axes=([1], [0]))  # (n, n, n)
        if k2 > 0:
            T = T + np.moveaxis(np.tensordot(V, N, axes=([1], [0])), 0, 1)
        if k3 > 0:
            T = T + np.moveaxis(np.tensordot(W, P, axes=([1], [0])), 0, 2)

        R = np.zeros_like(T)
        R[constrained_mask] = T[constrained_mask] - target[constrained_mask]
        loss = float(np.real(np.vdot(R, R)))
        dT = 2.0 * R

        gU = dT.reshape(n, n * n) @ M.reshape(k1, n * n).conj().T if k1 > 0 else np.zeros((n, 0), dtype=U.dtype)
        gM = (U.conj().T @ dT.reshape(n, n * n)).reshape(k1, n, n) if k1 > 0 else np.zeros((0, n, n), dtype=U.dtype)

        dT1 = np.moveaxis(dT, 1, 0).reshape(n, n * n)
        gV = dT1 @ N.reshape(k2, n * n).conj().T if k2 > 0 else np.zeros((n, 0), dtype=U.dtype)
        gN = (V.conj().T @ dT1).reshape(k2, n, n) if k2 > 0 else np.zeros((0, n, n), dtype=U.dtype)

        dT2 = np.moveaxis(dT, 2, 0).reshape(n, n * n)
        gW = dT2 @ P.reshape(k3, n * n).conj().T if k3 > 0 else np.zeros((n, 0), dtype=U.dtype)
        gP = (W.conj().T @ dT2).reshape(k3, n, n) if k3 > 0 else np.zeros((0, n, n), dtype=U.dtype)

        gz = np.concatenate([gU.ravel(), gM.ravel(), gV.ravel(), gN.ravel(), gW.ravel(), gP.ravel()])
        if complex_mode:
            g = np.concatenate([gz.real, gz.imag])
        else:
            g = gz.real
        return loss, g

    best_loss = 1e9
    for _ in range(n_restarts):
        x0 = rng.normal(0, 0.5, size=n_vars)
        res = minimize(
            loss_and_grad,
            x0,
            method="L-BFGS-B",
            jac=True,
            options={"maxiter": 600, "ftol": 1e-16, "gtol": 1e-12},
        )
        best_loss = min(best_loss, float(res.fun))
        if best_loss < 1e-18:
            break
    return {
        "slices": [k1, k2, k3],
        "total_slice_rank": k1 + k2 + k3,
        "complex": complex_mode,
        "min_feas_loss": best_loss,
        "feasible": bool(best_loss < 1e-10),
    }


def strassen_support_bound(support: np.ndarray, theta=(1 / 3, 1 / 3, 1 / 3)) -> float:
    """Compute Strassen's support functional max_{P in Delta(supp)} exp(sum theta_k H(P_k))."""
    idx = np.argwhere(support)
    m = len(idx)
    r1, r2, r3 = support.shape

    def neg_ent(logits):
        logits = logits - np.max(logits)
        p = np.exp(logits)
        p /= np.sum(p)
        p1 = np.bincount(idx[:, 0], weights=p, minlength=r1)
        p2 = np.bincount(idx[:, 1], weights=p, minlength=r2)
        p3 = np.bincount(idx[:, 2], weights=p, minlength=r3)
        H = 0.0
        for pk, th in zip((p1, p2, p3), theta):
            pk_pos = pk[pk > 1e-15]
            H += th * float(-np.sum(pk_pos * np.log(pk_pos)))
        return -H

    res = minimize(neg_ent, np.zeros(m), method="BFGS")
    return math.exp(-float(res.fun))


def main():
    t0 = time.time()
    print("=== Probe 1B: Non-Equivariant Cherry-3-Tensor & Full-Support CVZ 3-Tensor Audit ===")

    graphs = [
        ("C_5", adj_cycle(5), 2, SQRT5, 2.5),
        ("C_7^c", adj_complement(adj_cycle(7)), 2, VART_C7C, 7.0 / 3.0),
        ("C_7", adj_cycle(7), 3, VART_C7, 3.5),
    ]

    out = {}

    for gname, A, alpha, vart, alpha_star in graphs:
        n = A.shape[0]
        diag_mask, cherry_mask, full_mask = build_support_masks(A)
        print(f"\n=== {gname} (n={n}, alpha={alpha}, vartheta={vart:.6f}, alpha*={alpha_star:.6f}) ===")
        print(f"  Supports: diag={int(diag_mask.sum())}, cherry_free={int(cherry_mask.sum())}, full_free={int(full_mask.sum())}")

        g_res = {
            "n": n,
            "alpha": alpha,
            "vartheta": vart,
            "alpha_star": alpha_star,
            "git_semistability_check": {},
            "mode_rank_feasibility": {},
            "slice_rank_feasibility": {},
            "nullcone_support_feasibility": {},
        }

        # 1. GIT semistability check on generic T in cherry & full
        rng = np.random.default_rng(77)
        for sname, mask in [("cherry", cherry_mask), ("full", full_mask)]:
            T = np.zeros((n, n, n))
            T[diag_mask] = 1.0
            T[mask] = rng.normal(0, 1.0, size=int(mask.sum()))
            F_gen = compute_F_theta(T, n_restarts=6, complex_gl=False, seed=88, maxiter=80)
            g_res["git_semistability_check"][sname] = F_gen
            print(f"  [GIT generic {sname}] F^theta = {F_gen:.6f} (n={n})")

        # 2. Mode-rank feasibility (r, r, r) for r in {alpha, alpha+1, ...}
        ranks_to_test = [2, 3] if n == 5 else ([2, 3, 4] if gname == "C_7^c" else [3, 4, 5])
        for sname, mask in [("cherry", cherry_mask), ("full", full_mask)]:
            g_res["mode_rank_feasibility"][sname] = {}
            for r in ranks_to_test:
                res_R = check_tucker_feasibility(n, diag_mask, mask, r, complex_mode=False, n_restarts=8, seed=100 + r)
                res_C = check_tucker_feasibility(n, diag_mask, mask, r, complex_mode=True, n_restarts=6, seed=200 + r)
                g_res["mode_rank_feasibility"][sname][f"r={r}_R"] = res_R
                g_res["mode_rank_feasibility"][sname][f"r={r}_C"] = res_C
                print(
                    f"  [Mode-rank {sname:<6} r={r}] "
                    f"R: feas={str(res_R['feasible']):<5} (loss={res_R['min_feas_loss']:.2e}, F={res_R.get('F_theta_of_found_core', None)}) | "
                    f"C: feas={str(res_C['feasible']):<5} (loss={res_C['min_feas_loss']:.2e}, F={res_C.get('F_theta_of_found_core', None)})"
                )

        # 3. Direct slice-rank feasibility (k1, k2, k3)
        if gname in ("C_5", "C_7^c"):
            slice_configs = [(2, 0, 0), (1, 1, 0), (1, 1, 1), (2, 1, 0), (3, 0, 0)]
        else:
            slice_configs = [(3, 0, 0), (2, 1, 0), (1, 1, 1), (2, 1, 1), (2, 2, 0), (3, 1, 0), (4, 0, 0)]

        for sname, mask in [("cherry", cherry_mask), ("full", full_mask)]:
            g_res["slice_rank_feasibility"][sname] = []
            for k1, k2, k3 in slice_configs:
                sr = check_slice_rank_feasibility(
                    n, diag_mask, mask, k1, k2, k3, complex_mode=False, n_restarts=6, seed=300 + k1 * 10 + k2
                )
                g_res["slice_rank_feasibility"][sname].append(sr)
                print(
                    f"  [Slice-rank {sname:<6} ({k1},{k2},{k3}) tot={k1+k2+k3}] "
                    f"feas={str(sr['feasible']):<5} (loss={sr['min_feas_loss']:.2e})"
                )

        # 4. Unstable / Nullcone Tight-Support Core Feasibility
        # Test whether T = (U x V x W) C can be feasible with C supported on a strictly
        # unstable (nullcone) support S whose Strassen support functional rho(S) beats alpha*(G) or vartheta(G)!
        if gname in ("C_5", "C_7^c"):
            # In r=3:
            #  (a) Symmetric W3 support: a+b+c <= 2 (rho = 2.7551)
            #  (b) Tighter support: a+b+c <= 2 minus (0,1,1) perms? No, test maximal supports with rho < 2.5!
            #  (c) Asymmetric support: {(a,b,c) in {0,1,2}^3 : 2a + b + c <= 2} (rho ~ 2.41)
            #  (d) Support a+b+c <= 1 (W-state, rho = 1.89)
            #  (e) Block-triangular unstable support: a=0 OR (b=0 AND c=0) -> slice rank 2!
            r = 3
            supports = {}
            idx = np.indices((r, r, r))
            supports["sym_sum_le_2"] = (idx[0] + idx[1] + idx[2]) <= 2
            supports["asym_2a_b_c_le_2"] = (2 * idx[0] + idx[1] + idx[2]) <= 2
            supports["asym_3a_2b_c_le_3"] = (3 * idx[0] + 2 * idx[1] + idx[2]) <= 3
            supports["sym_sum_le_1"] = (idx[0] + idx[1] + idx[2]) <= 1
        else:
            # For C_7 in r=4:
            #  (a) a+b+c <= 3 (rho ~ 3.63)
            #  (b) a+b+c <= 2 (rho ~ 2.755 < 3 = alpha(C_7) -> impossible!)
            #  (c) 2a+b+c <= 3 (rho ~ 3.16 < vartheta(C_7)!)
            #  (d) 3a+2b+c <= 5 (rho ~ 3.30 < vartheta(C_7)!)
            r = 4
            supports = {}
            idx = np.indices((r, r, r))
            supports["sym_sum_le_3"] = (idx[0] + idx[1] + idx[2]) <= 3
            supports["asym_2a_b_c_le_3"] = (2 * idx[0] + idx[1] + idx[2]) <= 3
            supports["asym_3a_2b_c_le_5"] = (3 * idx[0] + 2 * idx[1] + idx[2]) <= 5
            supports["asym_2a_2b_c_le_4"] = (2 * idx[0] + 2 * idx[1] + idx[2]) <= 4

        for sup_name, sup_mask in supports.items():
            rho_val = strassen_support_bound(sup_mask)
            f_ch = check_tucker_feasibility(
                n, diag_mask, cherry_mask, r, core_support=sup_mask, complex_mode=False, n_restarts=8, seed=401
            )
            f_fu = check_tucker_feasibility(
                n, diag_mask, full_mask, r, core_support=sup_mask, complex_mode=True, n_restarts=6, seed=402
            )
            g_res["nullcone_support_feasibility"][sup_name] = {
                "r": r,
                "strassen_rho_sym": rho_val,
                "cherry_R": f_ch,
                "full_C": f_fu,
            }
            print(
                f"  [Nullcone {sup_name:<18} r={r} rho={rho_val:.4f}] "
                f"cherry_R: feas={str(f_ch['feasible']):<5} ({f_ch['min_feas_loss']:.2e}) | "
                f"full_C: feas={str(f_fu['feasible']):<5} ({f_fu['min_feas_loss']:.2e})"
            )

        out[gname] = g_res

    out_data = {
        "results": out,
        "elapsed_s": round(time.time() - t0, 3),
    }
    with open(OUT_PATH, "w") as f:
        json.dump(out_data, f, indent=2)
    print(f"\nSaved {OUT_PATH} in {out_data['elapsed_s']}s")


if __name__ == "__main__":
    main()
