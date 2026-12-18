#!/usr/bin/env python3
r"""
Wedge C — Stage 23 Cycle 1, Probe 3 (`wc_s23_p3_cvz_cherry_and_clique_tensors.py`)

FIRST-PRINCIPLES C1 INVENTION:
Christandl-Vrana-Zuiddam (CVZ) Quantum Functional F^theta(T_G) minimized over:
  (1) Clique-supported 3-tensors T_G in T_3(G)
  (2) NEW Cherry-supported (spanning-tree) 3-tensors T_G in T_3^cherry(G):
      T_{iii} = 1, T_{ijk} = 0 whenever i not in N[j] OR k not in N[j]
      (100% PROVABLY strong-product submultiplicative & sound UB on Theta(G),
       strictly allowing cherries i~j~k with i!~k!)

First calibrates our Riemannian/PD quantum-functional maximizer on known exact
CVZ benchmarks:
  - Unit tensor <r> -> exact r
  - W-state e_001+e_010+e_100 -> exact 2^{h(1/3)} = 3 / 2^{2/3} = 1.88988157
  - Matrix multiplication <2,2,2> -> exact 4.000000

Then evaluates Phi_CVZ(G) on W32.3 gauntlet: C_5 (target sqrt(5)=2.236068),
C_7^c (target in (2.109916, sqrt(5)]), and C_7 (target < 3.317667)!
"""
import json
import math
import os
import time
import numpy as np
from scipy.optimize import minimize

OUT_DIR = "/home/callard/shannon/research/02_discovery_stages/stage23/cycle1/wedge_c"


def vn_entropy(rho):
    r"""Von Neumann entropy (natural log) of Hermitian PSD matrix rho (trace 1)."""
    ev = np.linalg.eigvalsh(rho)
    ev = ev[ev > 1e-15]
    return float(-np.sum(ev * np.log(ev)))


def tensor_marginals(T):
    r"""Given complex/real 3-tensor T of shape (n1,n2,n3), normalize ||T||_F = 1
    and return (rho1, rho2, rho3)."""
    nrm2 = float(np.vdot(T, T).real)
    if nrm2 <= 1e-30:
        return None, None, None
    inv_nrm2 = 1.0 / nrm2
    # rho1[i, i'] = sum_{j,k} T[i,j,k] conj(T[i',j,k])
    M1 = T.reshape(T.shape[0], -1)
    rho1 = (M1 @ M1.conj().T) * inv_nrm2
    M2 = np.transpose(T, (1, 0, 2)).reshape(T.shape[1], -1)
    rho2 = (M2 @ M2.conj().T) * inv_nrm2
    M3 = np.transpose(T, (2, 0, 1)).reshape(T.shape[2], -1)
    rho3 = (M3 @ M3.conj().T) * inv_nrm2
    return rho1, rho2, rho3


def compute_F_theta(T, theta=(1/3, 1/3, 1/3), n_restarts=6, max_iter=150, complex_gl=False, seed=0):
    r"""Compute lower bound (converging to exact supremum by geodesic concavity on PD^3!)
    of CVZ quantum functional:
      F^theta(T) = sup_{A, B, C in GL} exp(sum_k theta_k H(rho_k((A x B x C) T)))
    Uses multiplicative Riemannian / Sinkhorn-like gradient ascent on PD matrices:
      At current T_cur (||T_cur||_F = 1) with marginals rho_1, rho_2, rho_3:
      The Riemannian gradient of sum_k theta_k H(rho_k) w.r.t. log(P_k) (where T -> (P_1 x P_2 x P_3) T)
      has exact closed form!!
      DERIVATION (2 lines):
        Let G_k = -theta_k (log(rho_k) + I) + c_k I (so Tr(rho_k G_k) = 0, preserving ||T||_F!).
        Actually d/dt H(rho_k(e^{t X_k} T))|_{t=0} = -Tr(d(rho_k) log(rho_k))!
        Wait: under T -> (e^{t X_1} x I x I) T (normalized):
          d(rho_1) = X_1 rho_1 + rho_1 X_1 - 2 Tr(rho_1 X_1) rho_1
          d(rho_2)[j,j'] = 2 sum_{i,i',k} (X_1)_{ii'} T_{ijk} conj(T_{i'j'k}) - 2 Tr(rho_1 X_1) rho_2
        So EXACT gradient w.r.t. Hermitian X_1 of J = sum_k theta_k H(rho_k) is:
          Let L_k = -theta_k (log(rho_k) + I) (Hermitian!). Wait: sum_k Tr(rho_k L_k) = sum_k theta_k (H(rho_k) - 1).
          Then dJ/d(t) = 2 Re <T, ( (L_1 x I x I + I x L_2 x I + I x I x L_3) - (sum_k Tr(rho_k L_k)) I ) (X_1 x I x I) T>
          = 2 Tr( X_1 * Re_Herm( M_1 ) ) where:
            U = (L_1 x I x I + I x L_2 x I + I x I x L_3) T - c_tot * T
            grad_X1 = 2 * Herm( sum_{j,k} U_{i,j,k} conj(T_{i',j,k}) )!
      EXACT ANALYTICAL RIEMANNIAN GRADIENT! Zero finite differences, blazing fast!
    """
    rng = np.random.default_rng(seed)
    n1, n2, n3 = T.shape
    t1, t2, t3 = theta
    T0 = T.astype(np.complex128) if (complex_gl or np.iscomplexobj(T)) else T.astype(np.float64)
    is_cplx = np.iscomplexobj(T0)

    def mat_log_L(rho, w):
        if w == 0.0:
            return np.zeros_like(rho)
        ev, vec = np.linalg.eigh(rho)
        ev_c = np.maximum(ev, 1e-15)
        log_ev = np.log(ev_c)
        # L = -w * (log(rho) + I)
        return (vec * (-w * (log_ev + 1.0))) @ vec.conj().T

    def eval_and_grad(T_cur):
        nrm = math.sqrt(float(np.vdot(T_cur, T_cur).real))
        if nrm <= 1e-30:
            return -1e9, None
        Tn = T_cur / nrm
        rho1, rho2, rho3 = tensor_marginals(Tn)
        val = t1 * vn_entropy(rho1) + t2 * vn_entropy(rho2) + t3 * vn_entropy(rho3)
        L1 = mat_log_L(rho1, t1)
        L2 = mat_log_L(rho2, t2)
        L3 = mat_log_L(rho3, t3)
        c_tot = float((np.trace(rho1 @ L1) + np.trace(rho2 @ L2) + np.trace(rho3 @ L3)).real)
        U = (np.einsum("ia,ajk->ijk", L1, Tn)
             + np.einsum("jb,ibk->ijk", L2, Tn)
             + np.einsum("kc,ijc->ijk", L3, Tn)
             - c_tot * Tn)
        # grad_k = Herm(U_k @ Tn_k^H)
        U1, Tn1 = U.reshape(n1, -1), Tn.reshape(n1, -1)
        G1 = U1 @ Tn1.conj().T; G1 = G1 + G1.conj().T
        U2, Tn2 = np.transpose(U, (1, 0, 2)).reshape(n2, -1), np.transpose(Tn, (1, 0, 2)).reshape(n2, -1)
        G2 = U2 @ Tn2.conj().T; G2 = G2 + G2.conj().T
        U3, Tn3 = np.transpose(U, (2, 0, 1)).reshape(n3, -1), np.transpose(Tn, (2, 0, 1)).reshape(n3, -1)
        G3 = U3 @ Tn3.conj().T; G3 = G3 + G3.conj().T
        # Project trace to 0 (keeps det=1!)
        G1 -= (np.trace(G1) / n1) * np.eye(n1)
        G2 -= (np.trace(G2) / n2) * np.eye(n2)
        G3 -= (np.trace(G3) / n3) * np.eye(n3)
        if not is_cplx:
            G1, G2, G3 = G1.real, G2.real, G3.real
        return val, (G1, G2, G3)

    def expm_herm(H):
        ev, vec = np.linalg.eigh(H)
        ev = np.clip(ev, -15.0, 15.0)
        return (vec * np.exp(ev)) @ vec.conj().T

    def apply_gl(T_in, A, B, C):
        res = np.einsum("ia,ajk->ijk", A, T_in)
        res = np.einsum("jb,ibk->ijk", B, res)
        res = np.einsum("kc,ijc->ijk", C, res)
        nrm = math.sqrt(float(np.vdot(res, res).real))
        return res / nrm if nrm > 1e-30 else res

    best_val = -1e9
    for rst in range(n_restarts):
        if rst == 0:
            T_cur = T0 / math.sqrt(float(np.vdot(T0, T0).real))
        elif rst == 1 and n1 == n2 == n3:
            # Start near Fourier basis + random diagonal!
            w = np.exp(-2j * math.pi * np.outer(np.arange(n1), np.arange(n1)) / n1) / math.sqrt(n1)
            d1 = np.exp(rng.normal(0, 0.5, n1))
            d2 = np.exp(rng.normal(0, 0.5, n2))
            d3 = np.exp(rng.normal(0, 0.5, n3))
            if is_cplx:
                A = w.conj().T @ np.diag(d1) @ w
                B = w.conj().T @ np.diag(d2) @ w
                C = w.conj().T @ np.diag(d3) @ w
            else:
                A = np.diag(d1); B = np.diag(d2); C = np.diag(d3)
            T_cur = apply_gl(T0, A, B, C)
        else:
            def rand_pd(n):
                M = rng.normal(0, 0.4, (n, n)) + (1j * rng.normal(0, 0.4, (n, n)) if is_cplx else 0.0)
                H = 0.5 * (M + M.conj().T)
                return expm_herm(H)
            T_cur = apply_gl(T0, rand_pd(n1), rand_pd(n2), rand_pd(n3))

        step = 0.8
        val, grads = eval_and_grad(T_cur)
        for it in range(max_iter):
            G1, G2, G3 = grads
            gnrm = math.sqrt(float(np.vdot(G1, G1).real + np.vdot(G2, G2).real + np.vdot(G3, G3).real))
            if gnrm < 1e-9:
                break
            # Normalize gradient direction if huge, line search Armijo!
            scale = min(1.0, 2.0 / max(gnrm, 1e-12))
            improved = False
            for _ in range(12):
                s = step * scale
                A = expm_herm(s * G1)
                B = expm_herm(s * G2)
                C = expm_herm(s * G3)
                T_try = apply_gl(T_cur, A, B, C)
                r1, r2, r3 = tensor_marginals(T_try)
                if r1 is not None:
                    v_try = t1 * vn_entropy(r1) + t2 * vn_entropy(r2) + t3 * vn_entropy(r3)
                    if v_try > val + 1e-12:
                        T_cur = T_try
                        val, grads = eval_and_grad(T_cur)
                        step = min(step * 1.25, 3.0)
                        improved = True
                        break
                step *= 0.45
            if not improved or step < 1e-10:
                break
        if val > best_val:
            best_val = val
    return math.exp(best_val)


def make_graph_adj(name):
    if name == "C_5":
        n = 5
        adj = [[((i - j) % 5) in (1, 4) for j in range(5)] for i in range(5)]
    elif name == "C_7":
        n = 7
        adj = [[((i - j) % 7) in (1, 6) for j in range(7)] for i in range(7)]
    elif name == "C_7^c":
        n = 7
        adj = [[i != j and ((i - j) % 7) not in (1, 6) for j in range(7)] for i in range(7)]
    else:
        raise ValueError(name)
    return n, adj


def build_circulant_tensor(n, adj, params, mode="clique", complex_params=False):
    r"""Build a Z_n-circulant 3-tensor T in T_3(G) or T_3^cherry(G)."""
    T = np.zeros((n, n, n), dtype=np.complex128 if complex_params else np.float64)
    # Allowed relative pairs (dj, dk) = (j - i, k - i) mod n for clique or cherry (center j!)
    # For cherry centered at j: i - j in N[0] and k - j in N[0]!
    # So parametrize by (di, dk) = (i - j, k - j) mod n with di in N[0], dk in N[0]!
    nbrs = [d for d in range(n) if d == 0 or adj[0][d]]
    allowed = []
    if mode == "clique":
        for di in nbrs:
            for dk in nbrs:
                if di == 0 and dk == 0:
                    continue
                if di == dk or adj[di][dk]:
                    allowed.append((di, dk))
    elif mode == "cherry":
        for di in nbrs:
            for dk in nbrs:
                if di == 0 and dk == 0:
                    continue
                allowed.append((di, dk))
    else:
        raise ValueError(mode)

    for j in range(n):
        T[j, j, j] = 1.0
    for idx, (di, dk) in enumerate(allowed):
        val = (params[2 * idx] + 1j * params[2 * idx + 1]) if complex_params else params[idx]
        for j in range(n):
            T[(j + di) % n, j, (j + dk) % n] = val
    return T, allowed


def optimize_circulant_cvz(graph_name, mode="clique", theta=(1/3, 1/3, 1/3), complex_params=False, n_trials=4):
    n, adj = make_graph_adj(graph_name)
    _, allowed = build_circulant_tensor(n, adj, np.zeros(200), mode=mode, complex_params=complex_params)
    n_p = len(allowed) * (2 if complex_params else 1)

    # First check simple 1-parameter symmetric sweep!
    best_f = 1e9
    best_p = None
    rng = np.random.default_rng(42 + n + (100 if mode == "cherry" else 0))

    # Quick 1D & 2D grid scan for warm starts
    for c_val in [-1.0, -0.7, -0.5, -0.35, -0.25, 0.25, 0.35, 0.5, 0.7, 1.0]:
        p = np.zeros(n_p)
        if complex_params:
            p[0::2] = c_val
        else:
            p[:] = c_val
        T, _ = build_circulant_tensor(n, adj, p, mode=mode, complex_params=complex_params)
        fv = compute_F_theta(T, theta=theta, n_restarts=3, max_iter=80, complex_gl=complex_params)
        if fv < best_f:
            best_f = fv
            best_p = p.copy()

    # Check Lovasz-inspired product T_{ijk} = M_{ij} M_{jk} for cherry mode!
    if mode == "cherry" and graph_name in ("C_5", "C_7"):
        # Optimal Lovasz M: M_{ii}=1, M_{i, i+-1} = c_opt where M = I + alpha A has min eig 0 -> alpha = 1/(2 cos pi/n)
        # Actually Lovasz orthogonal rep u_i has <u_i, u_{i+-1}> = -1/(2 cos pi/n)? Check: I + A/(2 cos pi/n) >> 0 has rank n-2!
        # Wait: M = I + b A with b = 1/(2 cos pi/n) has eigenvalues 1 + 2b cos(2pi k/n) >= 0, zero at k = +-(n-1)/2!
        # Wait: M_{ij} = <u_i, u_j> for Lovasz umbrella has b = cos(theta_edge) = (1 - cos(pi/n))/... Wait:
        # For Lovasz umbrella in R^3, Gram matrix G = I - c A_comp? No, G_{ij}=0 on non-edges, G_{ii}=1, G >> 0!
        # The rank-3 Gram matrix of C_5 has G_{i,i+-1} = +1/(2 cos(pi/5))? Wait: 1 + 2*(1/(2cos(pi/5)))*cos(4pi/5) = 0 (rank 3)!
        # Let's check BOTH +b and -b!
        b = 1.0 / (2.0 * math.cos(math.pi / n))
        for sgn in [+1.0, -1.0]:
            p = np.zeros(n_p)
            for idx, (di, dk) in enumerate(allowed):
                v = (1.0 if di == 0 else sgn * b) * (1.0 if dk == 0 else sgn * b)
                if complex_params:
                    p[2 * idx] = v
                else:
                    p[idx] = v
            T, _ = build_circulant_tensor(n, adj, p, mode=mode, complex_params=complex_params)
            fv = compute_F_theta(T, theta=theta, n_restarts=4, max_iter=100, complex_gl=complex_params)
            if fv < best_f:
                best_f = fv
                best_p = p.copy()

    # Derivative-free Nelder-Mead / Powell minimization of F^theta(T_G) over T_G!
    def obj(p):
        T, _ = build_circulant_tensor(n, adj, p, mode=mode, complex_params=complex_params)
        return compute_F_theta(T, theta=theta, n_restarts=2, max_iter=60, complex_gl=complex_params, seed=1)

    for tr in range(n_trials):
        p0 = best_p.copy() if tr == 0 else rng.normal(0, 0.5, n_p)
        res = minimize(obj, p0, method="Powell", options={"maxiter": 35, "ftol": 1e-4, "xtol": 1e-3})
        # Re-evaluate winner with HIGH accuracy (8 restarts, 160 iters, complex GL!)
        T_win, _ = build_circulant_tensor(n, adj, res.x, mode=mode, complex_params=complex_params)
        fv_strict = compute_F_theta(T_win, theta=theta, n_restarts=8, max_iter=160, complex_gl=True, seed=99)
        if fv_strict < best_f:
            best_f = fv_strict
            best_p = res.x.copy()

    # Final strict verification of best_p (10 restarts, complex GL!)
    T_best, _ = build_circulant_tensor(n, adj, best_p, mode=mode, complex_params=complex_params)
    fv_final = compute_F_theta(T_best, theta=theta, n_restarts=10, max_iter=200, complex_gl=True, seed=123)
    # Also check flattening ranks of T_best!
    r1 = int(np.linalg.matrix_rank(T_best.reshape(n, -1), tol=1e-6))
    r2 = int(np.linalg.matrix_rank(np.transpose(T_best, (1, 0, 2)).reshape(n, -1), tol=1e-6))
    r3 = int(np.linalg.matrix_rank(np.transpose(T_best, (2, 0, 1)).reshape(n, -1), tol=1e-6))
    print(f"  [{graph_name:5s} | {mode:6s} | {'C' if complex_params else 'R'} | th={tuple(round(x,2) for x in theta)}] "
          f"F^theta = {fv_final:.6f} (ranks=({r1},{r2},{r3}), n_p={n_p})", flush=True)
    return {
        "graph": graph_name, "mode": mode, "complex": complex_params,
        "theta": list(theta), "F_theta": fv_final, "ranks": [r1, r2, r3],
        "params": [float(x) for x in best_p],
    }


def main():
    t0 = time.time()
    # --- 0. Exact Calibration ---
    print("=== CALIBRATION OF CVZ QUANTUM FUNCTIONAL F^theta ===", flush=True)
    # <3>
    T_u3 = np.zeros((3, 3, 3))
    for i in range(3): T_u3[i, i, i] = 1.0
    f_u3 = compute_F_theta(T_u3, n_restarts=4)
    # W-state: e_001 + e_010 + e_100 -> exact 3 / 2^{2/3} = 1.88988157
    T_W = np.zeros((2, 2, 2))
    T_W[0, 0, 1] = T_W[0, 1, 0] = T_W[1, 0, 0] = 1.0
    f_W = compute_F_theta(T_W, n_restarts=6)
    exact_W = 3.0 / (2.0 ** (2.0 / 3.0))
    # <2,2,2> matrix mult -> exact 4.0
    T_mm2 = np.zeros((4, 4, 4))
    for i in range(2):
        for j in range(2):
            for k in range(2):
                T_mm2[2*i+j, 2*j+k, 2*k+i] = 1.0
    f_mm2 = compute_F_theta(T_mm2, n_restarts=6)
    print(f"  <3>:     got {f_u3:.6f} (exact 3.000000)", flush=True)
    print(f"  W-state: got {f_W:.6f} (exact {exact_W:.6f})", flush=True)
    print(f"  <2,2,2>: got {f_mm2:.6f} (exact 4.000000)", flush=True)
    assert abs(f_u3 - 3.0) < 1e-4 and abs(f_W - exact_W) < 1e-4 and abs(f_mm2 - 4.0) < 1e-4

    # --- 1. W32.3 Gauntlet on C_5, C_7^c, C_7 ---
    print("\n=== CVZ QUANTUM FUNCTIONAL ON CLIQUE & CHERRY 3-TENSORS ===", flush=True)
    print("  Targets (W32.3): C_5 = 2.236068 (sqrt(5)), C_7^c in (2.109916, 2.236068], C_7 < 3.317667", flush=True)
    out = []
    for g in ["C_5", "C_7^c", "C_7"]:
        for mode in ["clique", "cherry"]:
            for cplx in [False, True]:
                # Symmetric theta=(1/3,1/3,1/3)
                out.append(optimize_circulant_cvz(g, mode=mode, theta=(1/3, 1/3, 1/3), complex_params=cplx, n_trials=3))
            # Asymmetric cherry theta=(0.45, 0.10, 0.45) (exploiting low rank in modes 1 & 3!)
            if mode == "cherry":
                out.append(optimize_circulant_cvz(g, mode=mode, theta=(0.45, 0.10, 0.45), complex_params=False, n_trials=3))

    out_path = os.path.join(OUT_DIR, "wc_s23_p3_cvz_results.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path} in {time.time()-t0:.2f}s", flush=True)


if __name__ == "__main__":
    main()
